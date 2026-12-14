#include "Receiver.h"
#include "Constants.h"
#include "LiveEngine.h"

#include <QElapsedTimer>
#include <QFileInfo>
#include <QThread>
#include <QThreadPool>
#include <QtConcurrent/QtConcurrentMap>

#include <algorithm>
#include <memory>
#include <numeric>

namespace gnss {

namespace {

// Seconds a GPS tracking channel takes per sample on one thread. Measured by every tracking run; the first estimate
// comes from 16 MS/s recordings on an 8-thread laptop.
std::atomic<double> gTrackSecPerSample{1.2e-8};

// Time a channel takes per sample relative to GPS, for GPS, Galileo (BOC replicas, very early/late correlators)
// and GLONASS. Galileo measured at about 1.4-1.5.
constexpr double kTrackCost[3] = {1.0, 1.5, 1.0};

int trackKind(int prn)
{
    return isGalileo(prn) ? 1 : isGlonass(prn) ? 2 : 0;
}

// When the last of a set of jobs ends, on 'threads' threads: the running jobs end after the times in 'freeAt'
// (one per busy thread), and each waiting job starts, in order, on the first thread to become free.
double finishTime(std::vector<double> freeAt, const std::vector<double>& waiting, int threads)
{
    while (int(freeAt.size()) < threads) freeAt.push_back(0.0);
    if (freeAt.empty()) return 0.0;
    for (double job : waiting) *std::min_element(freeAt.begin(), freeAt.end()) += job;
    return *std::max_element(freeAt.begin(), freeAt.end());
}

} // namespace

// The outermost run function plans the run: it goes through the stages that have to be computed to reach its own.
// The run functions it calls on the way are part of that run.
class Receiver::RunScope
{
public:
    RunScope(Receiver& rx, int target) : rx_(rx), outer_(rx.planTo_ == 0)
    {
        if (!outer_) return;
        QMutexLocker lock(&rx_.progressMutex_);
        rx_.planFrom_ = std::clamp(rx_.stage_ + 1, int(StageAcquired), target);
        rx_.planTo_ = target;
        rx_.curStage_ = 0;
        rx_.lastOverall_ = 0;
        rx_.runTimer_.start();
    }
    ~RunScope()
    {
        if (!outer_) return;
        QMutexLocker lock(&rx_.progressMutex_);
        rx_.planTo_ = 0;
    }
    RunScope(const RunScope&) = delete;
    RunScope& operator=(const RunScope&) = delete;

private:
    Receiver& rx_;
    bool outer_;
};

Receiver::Receiver(QObject* parent) : QObject(parent)
{
    qRegisterMetaType<RunProgress>();
}

void Receiver::log(const QString& t)
{
    emit logMessage(t);
}

QString Receiver::stageName(int stage)
{
    switch (stage) {
    case StageAcquired: return QStringLiteral("Acquisition");
    case StageTracked: return QStringLiteral("Tracking");
    case StageDecoded: return QStringLiteral("Navigation message");
    case StageSolved: return QStringLiteral("Position solution");
    default: return QString();
    }
}

// Channels the tracking stage will have of GPS, Galileo and GLONASS: those acquired, or before acquisition a
// typical number
std::array<int, 3> Receiver::expectedChannels() const
{
    std::array<int, 3> n{0, 0, 0};
    if (stage_ >= StageTracked) {
        for (const auto& ch : trk) ++n[size_t(trackKind(ch.prn))];
        return n;
    }
    const int cap = settings.numChannels;
    if (stage_ >= StageAcquired) {
        for (const auto& r : acq.results)
            if (r.acquired) ++n[size_t(trackKind(r.prn))];
        for (int& k : n) k = std::min(k, cap);
        return n;
    }
    n[0] = settings.useGps() ? std::min(cap, 8) : 0;
    n[1] = settings.useGalileo() ? std::min(cap, 8) : 0;
    n[2] = settings.useGlonass() ? std::min(cap, 8) : 0;
    return n;
}

// How long a stage should take, used until the stage has gone far enough to measure its own rate. Negative: no idea.
double Receiver::estimateSeconds(int stage) const
{
    const double ms = settings.msToProcess > 0 ? std::min<double>(settings.msToProcess, fileDurationSec() * 1000.0)
                                               : fileDurationSec() * 1000.0;
    const std::array<int, 3> kinds = expectedChannels();
    const int channels = kinds[0] + kinds[1] + kinds[2];
    switch (stage) {
    case StageTracked: {
        // Each channel runs on one thread from start to end, GPS first, and the channels beyond the threads wait
        // for a free one
        const double gpsSec = ms / 1000.0 * settings.samplingFreq * gTrackSecPerSample.load();
        std::vector<double> jobs;
        for (int k = 0; k < 3; ++k) jobs.insert(jobs.end(), size_t(kinds[size_t(k)]), gpsSec * kTrackCost[k]);
        return finishTime({}, jobs, std::min(channels, std::max(1, QThreadPool::globalInstance()->maxThreadCount())));
    }
    case StageDecoded: return 0.05 + 1e-7 * channels * ms;   // both about 0.01 s for 6 channels over 70 s
    case StageSolved: return 0.05 + 1e-6 * ms;
    default: return -1;
    }
}

void Receiver::beginStage(int stage, const QString& detail)
{
    {
        QMutexLocker lock(&progressMutex_);
        curStage_ = stage;
        curPercent_ = 0;
        stageTimer_.start();
        curEstimate_ = estimateSeconds(stage);
        laterEstimate_ = 0;
        for (int s = stage + 1; s <= planTo_; ++s) laterEstimate_ += std::max(0.0, estimateSeconds(s));
    }
    report(stage, 0, detail);
}

void Receiver::report(int stage, int percent, const QString& detail, double stageLeftSec)
{
    QMutexLocker lock(&progressMutex_);
    percent = std::clamp(percent, 0, 100);
    if (stage != curStage_ || percent < curPercent_) return;     // late news from a worker thread
    curPercent_ = percent;

    RunProgress p;
    const int from = planTo_ > 0 ? planFrom_ : stage, to = planTo_ > 0 ? planTo_ : stage;
    p.steps = std::max(1, to - from + 1);
    p.step = std::clamp(stage - from + 1, 1, p.steps);
    p.stage = stageName(stage);
    p.stagePercent = percent;
    p.detail = detail;
    p.elapsedSec = runTimer_.isValid() ? runTimer_.elapsed() / 1000.0 : 0;

    // The rest of this stage at the rate it has had so far, once that can be measured, plus estimates of the
    // stages after it. The overall percentage is the share of that total time already spent; it never goes back.
    const double inStage = stageTimer_.elapsed() / 1000.0;
    double left = -1;
    if (percent >= 100) left = 0;
    else if (stageLeftSec >= 0) left = stageLeftSec;
    else if (percent >= 2 && inStage >= 1.0) left = inStage * (100 - percent) / percent;
    else if (curEstimate_ >= 0) left = std::max(curEstimate_ - inStage, 0.0);
    if (left >= 0) {
        p.remainingSec = left + laterEstimate_;
        const double total = p.elapsedSec + p.remainingSec;
        if (total > 0) lastOverall_ = std::max(lastOverall_, int(100.0 * p.elapsedSec / total));
    }
    lastOverall_ = stage >= to && percent >= 100 ? 100 : std::min(lastOverall_, 99);
    p.overallPercent = lastOverall_;
    emit progressChanged(p);
}

bool Receiver::openFile(const QString& path, QString* error)
{
    resetResults();
    liveDescription.clear();
    double fs = settings.samplingFreq, fif = settings.ifFreq;
    SampleFormat fmt = settings.format;
    const bool parsed = ReceiverSettings::parseFileName(path, &fs, &fif, &fmt);
    if (parsed) {
        settings.samplingFreq = fs;
        settings.ifFreq = fif;
        settings.format = fmt;
    }
    settings.fileName = path;
    // A GLONASS recording is centred on a different frequency, so nothing else could be in it
    if (QFileInfo(path).fileName().contains(QLatin1String("glonass"), Qt::CaseInsensitive))
        settings.constellations = Constellations::GlonassOnly;
    else if (settings.useGlonass())
        settings.constellations = Constellations::GpsGalileo;
    if (!source.open(path, settings.format, settings.skipBytes, error)) return false;
    log(QStringLiteral("Opened %1 (%2 MB, %3 samples, %4 s)")
            .arg(QFileInfo(path).fileName())
            .arg(source.fileSize() / 1048576.0, 0, 'f', 1)
            .arg(source.numSamples())
            .arg(fileDurationSec(), 0, 'f', 3));
    if (parsed)
        log(QStringLiteral("From file name: fs = %1 MHz, IF = %2 MHz, format = %3")
                .arg(fs / 1e6, 0, 'f', 6).arg(fif / 1e6, 0, 'f', 6).arg(sampleFormatName(fmt)));
    else
        log(QStringLiteral("Sampling/IF frequency not found in the file name - check the settings"));
    return true;
}

bool Receiver::reopen(QString* error)
{
    resetResults();
    if (settings.fileName.isEmpty()) return false;
    return source.open(settings.fileName, settings.format, settings.skipBytes, error);
}

void Receiver::resetResults()
{
    acq = AcquisitionOutput();
    trk.clear();
    nav.clear();
    gnav = GlobalNavData();
    pvt = PvtOutput();
    stage_ = StageNone;
    for (double& t : stageTime_) t = 0;
}

void Receiver::closeFile()
{
    resetResults();
    source.close();
    liveDescription.clear();
    settings.fileName.clear();
}

void Receiver::applyLiveSnapshot(LiveSnapshot&& snap)
{
    settings.samplingFreq = snap.samplingFreq;
    settings.ifFreq = snap.ifFreq;
    settings.format = source.format();
    if (snap.hasAcq) acq = std::move(snap.acq);
    trk = std::move(snap.trk);
    nav = std::move(snap.nav);
    gnav = std::move(snap.gnav);
    pvt = std::move(snap.pvt);
    stage_ = snap.stage;
}

double Receiver::fileDurationSec() const
{
    return settings.samplingFreq > 0 ? double(source.numSamples()) / settings.samplingFreq : 0;
}

int Receiver::channelOfPrn(int prn) const
{
    for (size_t i = 0; i < trk.size(); ++i)
        if (trk[i].prn == prn) return int(i);
    return -1;
}

bool Receiver::runAcquisition()
{
    if (!source.isOpen()) { log(QStringLiteral("No file open")); return false; }
    RunScope scope(*this, StageAcquired);
    clearCancel();
    QElapsedTimer t;
    t.start();
    if (settings.useGps())
        log(QStringLiteral("GPS acquisition: %1 PRNs, +/-%2 Hz in %3 Hz steps, %4 ms non-coherent")
                .arg(settings.prnList().size()).arg(settings.acqSearchBand).arg(settings.acqStep).arg(settings.acqNonCoherent));
    if (settings.useGalileo())
        log(QStringLiteral("Galileo acquisition: E1-B and E1-C of %1 satellites, %2 x 4 ms non-coherent")
                .arg(kGalileoMaxSv).arg(settings.galNonCoherent));
    beginStage(StageAcquired, QStringLiteral("Reading the signal %1 ms into the recording").arg(settings.acqStartMs));
    acq = Acquisition::run(source, settings, &cancel_, [this](int p, const QString& what) { report(StageAcquired, p, what); });
    trk.clear(); nav.clear(); pvt = PvtOutput(); gnav = GlobalNavData();
    if (!acq.error.isEmpty()) {
        log(QStringLiteral("Acquisition failed: %1").arg(acq.error));
        stage_ = StageNone;
        return false;
    }
    QStringList found;
    for (const auto& r : acq.results)
        if (r.acquired) found << QStringLiteral("%1 (%2)").arg(isGalileo(r.prn) ? satName(r.prn) : QString::number(r.prn)).arg(r.metric, 0, 'f', 1);
    log(QStringLiteral("Acquisition finished in %1 s: %2 satellites acquired: %3")
            .arg(acq.elapsedSec, 0, 'f', 2).arg(found.size()).arg(found.join(", ")));
    stage_ = StageAcquired;
    stageTime_[StageAcquired] = t.elapsed() / 1000.0;
    emit stageCompleted(stage_);
    return true;
}

bool Receiver::runTracking()
{
    RunScope scope(*this, StageTracked);
    if (stage_ < StageAcquired && !runAcquisition()) return false;
    clearCancel();
    QElapsedTimer t;
    t.start();
    std::vector<const AcqResult*> sel;
    for (const auto& r : acq.results)
        if (r.acquired) sel.push_back(&r);
    // Strongest first, up to numChannels per constellation: the two metrics are not comparable
    std::sort(sel.begin(), sel.end(), [](const AcqResult* a, const AcqResult* b) {
        if (isGalileo(a->prn) != isGalileo(b->prn)) return isGalileo(b->prn);
        if (isGlonass(a->prn) != isGlonass(b->prn)) return isGlonass(b->prn);
        return a->metric > b->metric;
    });
    int nGps = 0, nGal = 0, nGlo = 0;
    sel.erase(std::remove_if(sel.begin(), sel.end(), [&](const AcqResult* r) {
        return ++(isGlonass(r->prn) ? nGlo : isGalileo(r->prn) ? nGal : nGps) > settings.numChannels;
    }), sel.end());
    if (sel.empty()) { log(QStringLiteral("No satellites to track")); return false; }

    trk.assign(sel.size(), TrackingChannel());
    nav.clear(); pvt = PvtOutput(); gnav = GlobalNavData();
    const double msTotalEst = std::max(1.0, fileDurationSec() * 1000.0 - settings.acqStartMs);
    const double msAll = (settings.msToProcess > 0 ? std::min<double>(settings.msToProcess, msTotalEst) : msTotalEst) * sel.size();
    log(QStringLiteral("Tracking %1 channels over %2 s of data (%3)")
            .arg(sel.size()).arg(msAll / sel.size() / 1000.0, 0, 'f', 1).arg(settings.summary()));

    // Per channel: ms of signal tracked so far, and when it started and finished (ms on 'clock', -1: not yet)
    const int n = int(sel.size());
    std::unique_ptr<std::atomic<qint64>[]> chMs(new std::atomic<qint64>[size_t(n)]);
    std::unique_ptr<std::atomic<qint64>[]> chStart(new std::atomic<qint64>[size_t(n)]);
    std::unique_ptr<std::atomic<qint64>[]> chEnd(new std::atomic<qint64>[size_t(n)]);
    for (int i = 0; i < n; ++i) {
        chMs[size_t(i)] = 0;
        chStart[size_t(i)] = -1;
        chEnd[size_t(i)] = -1;
    }
    beginStage(StageTracked, QStringLiteral("Starting %1 channels").arg(n));
    QElapsedTimer clock;
    clock.start();
    std::vector<int> idx(sel.size());
    std::iota(idx.begin(), idx.end(), 0);
    QFuture<void> fut = QtConcurrent::map(idx, [&](const int& i) {
        TrackingChannel& ch = trk[size_t(i)];
        ch.channel = i;
        ch.prn = sel[size_t(i)]->prn;
        const qint64 start = acq.startSample + sel[size_t(i)]->codePhase;
        chStart[size_t(i)] = clock.elapsed();
        Tracking::trackChannel(source, settings, *sel[size_t(i)], start, ch, &cancel_, &chMs[size_t(i)]);
        chEnd[size_t(i)] = clock.elapsed();
    });

    // Time the rest needs: every channel goes on at the rate its system's channels have had so far, each on a
    // thread of its own, and a waiting channel starts when a thread becomes free. The stage's overall rate would
    // promise too much: with more channels than threads the last ones run with threads to spare, and they are
    // the Galileo channels, which are slower.
    const double msPerChannel = msAll / n;
    const int threads = std::min(n, std::max(1, QThreadPool::globalInstance()->maxThreadCount()));
    const auto secondsLeft = [&](qint64 now) {
        double ms[3] = {0, 0, 0}, busy[3] = {0, 0, 0}, gpsMs = 0, allBusy = 0;
        for (int i = 0; i < n; ++i) {
            const qint64 s0 = chStart[size_t(i)].load();
            if (s0 < 0) continue;
            const qint64 e = chEnd[size_t(i)].load();
            const int k = trackKind(sel[size_t(i)]->prn);
            const double b = ((e >= 0 ? e : now) - s0) / 1000.0, m = double(chMs[size_t(i)].load(std::memory_order_relaxed));
            ms[k] += m;
            busy[k] += b;
            gpsMs += m * kTrackCost[k];
            allBusy += b;
        }
        if (allBusy < 1.0 || gpsMs <= 0) return -1.0;
        // ms of signal per second for one channel of a system; from the other systems while it has none running
        const auto rate = [&](int k) { return busy[k] >= 1.0 && ms[k] > 0 ? ms[k] / busy[k] : gpsMs / allBusy / kTrackCost[k]; };
        std::vector<double> freeAt, waiting;                 // seconds each running channel and waiting one needs
        for (int i = 0; i < n; ++i) {
            const double r = rate(trackKind(sel[size_t(i)]->prn));
            if (chStart[size_t(i)].load() < 0) waiting.push_back(msPerChannel / r);
            else if (chEnd[size_t(i)].load() < 0)
                freeAt.push_back(std::max(0.0, msPerChannel - double(chMs[size_t(i)].load(std::memory_order_relaxed))) / r);
        }
        return finishTime(freeAt, waiting, threads);
    };

    // Report which channels are running, how far into the signal they are, and how many are finished or waiting
    while (!fut.isFinished()) {
        QThread::msleep(100);
        const qint64 now = clock.elapsed();
        qint64 sum = 0, runningMs = 0;
        int done = 0, waiting = 0;
        QStringList running;
        for (int i = 0; i < n; ++i) {
            const qint64 m = chMs[size_t(i)].load(std::memory_order_relaxed);
            sum += m;
            if (chStart[size_t(i)].load() < 0) ++waiting;
            else if (chEnd[size_t(i)].load() < 0) { running << satName(sel[size_t(i)]->prn); runningMs += m; }
            else ++done;
        }
        QString what;
        if (!running.isEmpty())
            what = QStringLiteral("Running %1 (at %2 of %3 s of signal); ").arg(running.join(QStringLiteral(", ")))
                       .arg(runningMs / 1000.0 / running.size(), 0, 'f', 1).arg(msPerChannel / 1000.0, 0, 'f', 1);
        what += QStringLiteral("%1 of %2 channels finished").arg(done).arg(n);
        if (waiting > 0) what += QStringLiteral(", %1 waiting for a thread").arg(waiting);
        report(StageTracked, int(std::min(99.0, 100.0 * double(sum) / msAll)), what, secondsLeft(now));
    }
    fut.waitForFinished();
    if (isCancelled()) { log(QStringLiteral("Tracking cancelled")); stage_ = StageAcquired; return false; }
    // Calibrates the estimate of the next tracking run
    {
        double busy = 0, gpsSamples = 0;
        for (int i = 0; i < n; ++i) {
            busy += (chEnd[size_t(i)].load() - chStart[size_t(i)].load()) / 1000.0;
            gpsSamples += double(chMs[size_t(i)].load()) / 1000.0 * settings.samplingFreq * kTrackCost[trackKind(sel[size_t(i)]->prn)];
        }
        if (busy > 0.5 && gpsSamples > 0) gTrackSecPerSample = busy / gpsSamples;
    }
    report(StageTracked, 100, QStringLiteral("%1 channels tracked").arg(n));
    for (const auto& ch : trk)
        log(QStringLiteral("  Ch %1 %2: %3 ms, mean C/N0 %4 dB-Hz, phase lock %5 %, final Doppler %6 Hz, %7 s")
                .arg(ch.channel).arg(satName(ch.prn)).arg(ch.numMs * ch.periodMs).arg(ch.meanCn0, 0, 'f', 1)
                .arg(ch.lockFraction * 100, 0, 'f', 1).arg(ch.finalDoppler, 0, 'f', 1).arg(ch.elapsedSec, 0, 'f', 1));
    for (const auto& ch : trk)
        if (ch.sidePeakJumps > 0)
            log(QStringLiteral("  Ch %1 %2: moved off a BOC side peak %3 time(s)").arg(ch.channel).arg(satName(ch.prn)).arg(ch.sidePeakJumps));
    for (const auto& ch : trk)
        if (ch.carrierPullIns > 0)
            log(QStringLiteral("  Ch %1 %2: lost phase lock and pulled the carrier in again %3 time(s)")
                    .arg(ch.channel).arg(satName(ch.prn)).arg(ch.carrierPullIns));
    stage_ = StageTracked;
    stageTime_[StageTracked] = t.elapsed() / 1000.0;
    log(QStringLiteral("Tracking finished in %1 s").arg(stageTime_[StageTracked], 0, 'f', 1));
    emit stageCompleted(stage_);
    return true;
}

bool Receiver::runNavigation()
{
    RunScope scope(*this, StageDecoded);
    if (stage_ < StageTracked && !runTracking()) return false;
    QElapsedTimer t;
    t.start();
    const int n = int(trk.size());
    beginStage(StageDecoded, QStringLiteral("Bit sync and decoding of %1 channels").arg(n));
    nav.assign(trk.size(), NavChannel());
    std::vector<int> idx(trk.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::atomic<int> done{0};
    QtConcurrent::blockingMap(idx, [&](const int& i) {
        nav[size_t(i)] = nav::decodeChannel(trk[size_t(i)], settings);
        const int d = ++done;
        report(StageDecoded, 95 * d / std::max(1, n), QStringLiteral("Bit sync and decoding: %1 finished, %2 of %3 channels")
                                                         .arg(satName(trk[size_t(i)].prn)).arg(d).arg(n));
    });
    report(StageDecoded, 95, QStringLiteral("Collecting almanac, ionosphere and UTC parameters"));
    nav::collectGlobal(nav, gnav);
    for (const auto& n : nav) {
        if (isGalileo(n.prn)) {
            log(QStringLiteral("  %1: page sync %2, symbol SNR %3 dB, %4 of %5 I/NAV words pass the CRC, %6 TOW errors, %7")
                    .arg(satName(n.prn)).arg(n.bitSyncOk ? "ok" : "FAILED").arg(n.bitSnrDb, 0, 'f', 1)
                    .arg(n.parityOkWords).arg(n.parityTotalWords).arg(n.inavTowErrors).arg(n.status));
            continue;
        }
        int ok = 0;
        for (const auto& sf : n.subframes) ok += sf.allParityOk() ? 1 : 0;
        log(QStringLiteral("  %1: bit sync %2 (offset %3 ms, %4 %), bit SNR %5 dB, %6 subframes (%7 fully parity-OK), words %8/%9, %10")
                .arg(satName(n.prn)).arg(n.bitSyncOk ? "ok" : "FAILED").arg(n.bitOffset)
                .arg(n.bitSyncConfidence * 100, 0, 'f', 0).arg(n.bitSnrDb, 0, 'f', 1)
                .arg(n.subframes.size()).arg(ok).arg(n.parityOkWords).arg(n.parityTotalWords).arg(n.status));
    }
    if (gnav.ionoUtc.valid) log(QStringLiteral("Ionospheric/UTC parameters decoded from PRN %1").arg(gnav.ionoUtc.sourcePrn));
    else log(QStringLiteral("Subframe 4 page 18 (iono/UTC) not in the recording - no ionospheric correction"));
    if (gnav.galileo.ggtoValid)
        log(QStringLiteral("Broadcast GPS-Galileo time offset: %1 ns").arg(gnav.galileo.a0g * 1e9, 0, 'f', 2));
    int nAlm = 0;
    for (int i = 1; i <= 32; ++i) nAlm += gnav.almanac[i].valid ? 1 : 0;
    log(QStringLiteral("Almanac entries decoded: %1").arg(nAlm));
    stage_ = StageDecoded;
    stageTime_[StageDecoded] = t.elapsed() / 1000.0;
    report(StageDecoded, 100, QStringLiteral("%1 channels decoded").arg(n));
    emit stageCompleted(stage_);
    return true;
}

bool Receiver::runPvt()
{
    RunScope scope(*this, StageSolved);
    if (stage_ < StageDecoded && !runNavigation()) return false;
    QElapsedTimer t;
    t.start();
    beginStage(StageSolved, QStringLiteral("Choosing satellites with ephemeris and timing"));
    pvt = pvt::solve(trk, nav, gnav, settings, [this](int p, const QString& what) { report(StageSolved, p, what); });
    for (const QString& l : pvt.log) log(QStringLiteral("  ") + l);
    if (!pvt.error.isEmpty()) {
        log(QStringLiteral("Position solution failed: %1").arg(pvt.error));
        stage_ = StageDecoded;
        report(StageSolved, 100, QStringLiteral("Failed: %1").arg(pvt.error));
        emit stageCompleted(stage_);
        return false;
    }
    if (pvt.nGps > 0 && pvt.nGalileo > 0)
        log(QStringLiteral("Combined fix: %1 GPS and %2 Galileo satellites, mean Galileo-GPS bias %3 m")
                .arg(pvt.nGps).arg(pvt.nGalileo).arg(pvt.meanIsb, 0, 'f', 2));
    log(QStringLiteral("Position: %1 valid fixes, lat %2 deg, lon %3 deg, h %4 m; std E/N/U = %5/%6/%7 m; mean PDOP %8")
            .arg(pvt.nValid)
            .arg(pvt.meanLlh.lat * 180.0 / kPi, 0, 'f', 7).arg(pvt.meanLlh.lon * 180.0 / kPi, 0, 'f', 7)
            .arg(pvt.meanLlh.h, 0, 'f', 2).arg(pvt.stdE, 0, 'f', 2).arg(pvt.stdN, 0, 'f', 2).arg(pvt.stdU, 0, 'f', 2)
            .arg(pvt.meanPdop, 0, 'f', 2));
    stage_ = StageSolved;
    stageTime_[StageSolved] = t.elapsed() / 1000.0;
    report(StageSolved, 100, QStringLiteral("%1 fixes").arg(pvt.nValid));
    emit stageCompleted(stage_);
    return true;
}

bool Receiver::runAll()
{
    stage_ = StageNone;
    RunScope scope(*this, StageSolved);
    return runAcquisition() && runTracking() && runNavigation() && runPvt();
}

} // namespace gnss
