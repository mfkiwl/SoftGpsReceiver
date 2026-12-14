#pragma once

#include "Acquisition.h"
#include "NavMessage.h"
#include "Pvt.h"
#include "Settings.h"
#include "SignalSource.h"
#include "Tracking.h"

#include <QElapsedTimer>
#include <QMetaType>
#include <QMutex>
#include <QObject>
#include <QString>
#include <algorithm>
#include <array>
#include <atomic>
#include <vector>

namespace gnss {

struct LiveSnapshot;

// How far a run of the stages has got, for a progress display
struct RunProgress
{
    int step = 0;                 // stage of the run being worked on, counted from 1
    int steps = 0;                // stages the run goes through
    QString stage;                // name of that stage
    int stagePercent = 0;
    int overallPercent = 0;       // share of the run's estimated time already spent
    QString detail;               // what is being worked on right now
    double elapsedSec = 0;        // since the run started
    double remainingSec = -1;     // estimate for the rest of the run; negative while unknown
};

// Owns the signal source and all processing results, and runs the pipeline
// stages. Stages are intended to run on a worker thread; signals are emitted
// from that thread (connections to GUI objects become queued automatically).
class Receiver : public QObject
{
    Q_OBJECT
public:
    enum Stage { StageNone = 0, StageAcquired, StageTracked, StageDecoded, StageSolved };
    Q_ENUM(Stage)

    explicit Receiver(QObject* parent = nullptr);

    ReceiverSettings settings;
    SignalSource source;
    QString liveDescription;       // what is streaming, while results come from a radio

    AcquisitionOutput acq;
    std::vector<TrackingChannel> trk;
    std::vector<NavChannel> nav;
    GlobalNavData gnav;
    PvtOutput pvt;

    int stage() const { return stage_; }
    // Forces the given stage and all later ones to be recomputed by the next run.
    // Call only while no stage is running.
    void invalidateFrom(int stage) { stage_ = std::max(0, std::min(stage_, stage - 1)); }
    double stageSeconds(int s) const { return stageTime_[std::clamp(s, 0, 4)]; }

    bool openFile(const QString& path, QString* error);   // also applies the file-name settings
    bool reopen(QString* error);                          // after a format/skip change
    void closeFile();                                     // lets go of the samples and all results
    void resetResults();
    // Replaces the results with what the live engine has so far (GUI thread)
    void applyLiveSnapshot(LiveSnapshot&& snap);

    bool runAcquisition();
    bool runTracking();
    bool runNavigation();       // bit sync, decoding, ephemeris
    bool runPvt();
    bool runAll();

    void cancel() { cancel_ = true; }
    bool isCancelled() const { return cancel_.load(); }
    void clearCancel() { cancel_ = false; }

    double fileDurationSec() const;
    int channelOfPrn(int prn) const;
    static QString stageName(int stage);

signals:
    void logMessage(const QString& text);
    // From the worker thread and the thread pool: connect with a queued connection
    void progressChanged(const gnss::RunProgress& progress);
    void stageCompleted(int stage);

private:
    class RunScope;
    void log(const QString& t);
    void beginStage(int stage, const QString& detail);
    // stageLeftSec: the caller's own estimate of the time the stage still needs; negative to extrapolate its rate
    void report(int stage, int percent, const QString& detail, double stageLeftSec = -1);
    double estimateSeconds(int stage) const;
    std::array<int, 3> expectedChannels() const;

    std::atomic<bool> cancel_{false};
    int stage_ = StageNone;
    double stageTime_[5] = {0, 0, 0, 0, 0};

    // Progress of a run. report() is called from worker threads, so all of this is guarded by progressMutex_.
    QMutex progressMutex_;
    int planFrom_ = 0, planTo_ = 0;       // stages the current run goes through (planTo_ 0: no run)
    QElapsedTimer runTimer_, stageTimer_;
    int curStage_ = 0, curPercent_ = 0, lastOverall_ = 0;
    double curEstimate_ = -1;             // seconds the current stage should take (negative: unknown)
    double laterEstimate_ = 0;            // seconds the stages after it should take
};

} // namespace gnss

Q_DECLARE_METATYPE(gnss::RunProgress)
