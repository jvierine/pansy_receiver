# Meteor consensus and interferometric grouping

The standalone diagnostic does not change production metadata. An optional
realtime grouping backend is described below; offline tests need no restart.

Uses a pinned Git revision of `rdigital_rf` with its numeric Digital Metadata
reader. Native HDF5 is required; `--features static-hdf5` builds HDF5 into the
binary when the build host and receiver have different HDF5 ABIs. No private
observations belong in Git.

```sh
cargo test --manifest-path meteor/consensus/Cargo.toml
cargo run --release --manifest-path meteor/consensus/Cargo.toml -- \
  /path/to/metadata/mf START_SAMPLE END_EXCLUSIVE
```

Reads explicit half-open windows up to 10 seconds, at most 4096 input
rows (oversized windows are errors, not silently truncated). Use `--detections`
to exercise the same reader on already selected legacy detections; that is an
I/O smoke test, not an independent detection-recall measurement. The command
prints a diagnostic summary. `--output FILE.h5` optionally writes diagnostic
points and membership atomically; it does not write production metadata.
Legacy floating-point pulse indices are accepted only when finite, integral,
nonnegative and below 2^53; they are never silently rounded.

Local smoke replay: detections channel, samples
`1746541806935733..1746541816935733`, contains two records and 104 points.
The initial constant radial-speed prototype fragmented these into five groups.
The quadratic model returns two groups (78 and 24 points) in approximately
3 ms on the development Mac. This is not ground truth or a receiver benchmark.

## Method and limits

- Deterministic, bounded pair consensus with local least-squares refitting.
  Range and radial velocity must agree with the same quadratic range model
  with constant radial acceleration. This is not the final 3-D trajectory
  fit, and radial acceleration is not an estimate of physical drag alone.
- Strong seeds use the existing linear SNR 7 threshold (8.45 dB). Growth uses
  linear SNR 2 (3.01 dB), at least four strong seeds, six distinct pulses and
  60 ms duration. These are provisional values, not tuned on real data.
- Range tolerance is 0.5 km and radial-velocity tolerance is 3 km/s. No minimum
  radial speed is imposed. Head/trail discrimination is still required later.
- Groups cannot bridge 150 ms gaps. Selected rows are exclusive across tracks;
  near-duplicate peaks within a selected pulse/model are suppressed. At most
  one point per pulse is retained within a track. Five-beam cycling is handled
  through the actual sample timestamps, not a presumed adjacent-pulse interval.
- At most 512 hypotheses per extracted track and 16 tracks per input window.
  This controls work, but does not prove real-time throughput or completeness.
- No receiver-phase observables are present in the current `mf` channel.
  Do not substitute transmit beam IDs for interferometric direction. Tracks
  indistinguishable in range/Doppler cannot yet be separated. The raw producer
  currently saves only one peak per pulse, so it may already have lost weaker
  simultaneous echoes before this prototype sees them.
- Quadratic range is a short-arc approximation. Higher-order curvature,
  threshold calibration, window-boundary reconciliation, and alias-aware
  angular continuity remain to be validated before a production cutover.

## Next gates

1. Compare old/new grouping on bounded raw `mf` windows with manually identified
   overlapping meteors and weak edges; record purity, recall and runtime in HDF5.
2. Preserve additional local peaks and calibrated complex receiver amplitudes
   in a separate shadow metadata channel. Compare interferometric consistency
   without prematurely choosing one alias.
3. Shadow-run on the receiver with bounded CPU/I/O and independent checkpoints.
   Do not write to `detections`, `cut`, or advance their progress markers.
4. Only after inspection and throughput checks, switch one service with a
   rollback path; any interruption must remain below 60 seconds. Never rebuild
   binaries or replay historical data while the production service is stopped.

## Finite station shadow replay

`shadow_batch.py METADATA START_SAMPLE END_EXCLUSIVE OUTPUT.h5` processes at
most five minutes in two-second windows. Reading and fitting are native Rust;
Python only runs bounded jobs and collects HDF5 diagnostics. Each window must
finish within 30 seconds. A failed window aborts the batch, not silently skips
data. Use a resource-limited transient service (CPUQuota=20%, Nice=10,
MemoryMax=256M, RuntimeMaxSec=300), without modifying any production service.

The MF reader includes the preceding 32 ms batch, clips pulse times exactly,
and applies the legacy TX-power gate (all pulses > 1e9) before fitting. Only
finite points above the growth threshold enter consensus. Float products are
float32, sample IDs int64, and membership IDs int32 (-1 means unassigned).
These windows are not reconciled across boundaries: track counts are window
fragments, NOT a meteor catalogue or detection-recall estimate. No angular
disambiguation or head/trail decision is made by this prototype.

Integration test: `conda run -n base python meteor/consensus/tests/check_cli.py`.

## Hourly diagnostic deployment

After installing the native binary, run `bash receiver/install_consensus_shadow.sh`.
This installs ONLY the separate shadow timer, never restarts acquisition or any
production processor. It samples the latest complete minute once per hour and
skips stale (>1 hour), future or insufficient metadata. Each job is limited to
20% of one CPU, 256 MiB and five minutes, with production paths read-only in
the service. No historical catch-up or network transfer is performed.

Only `hourly_*.h5` in `/media/analysis/shadow/meteor_consensus` are rotated:
at most 48 files or 64 MiB, whichever is reached first. Manually requested
`replay_*.h5` files are preserved. Failed/interrupted partial files are cleaned
at the next invocation. Exclusive locking prevents concurrent manual jobs.
Stored model residuals and per-track pulse uniqueness are checked before
publication, and summary counts/runtime are HDF5 attributes. These checks
do NOT establish meteor purity or completeness; visual/labelled validation
and interferometric consistency remain prerequisites for live grouping.

Inspect `journalctl --user -u pansy-consensus-shadow.service` and stop sampling
with `systemctl --user disable --now pansy-consensus-shadow.timer` (stop the
service too to cancel an in-progress sample). Python test:
`conda run -n base python -m unittest discover -s meteor/consensus/tests -p 'test_*.py'`.

## Interferometric grouping backend

`PANSY_GROUPING_BACKEND=rust_phase` replaces the grouping inside `cluster_mf.py`.
For each existing MF peak, it reads the corresponding 20-pulse raw batch,
recomputes only that range gate using the native filter, verifies the Doppler
bin against MF metadata, and retains seven complex receiver amplitudes. The
per-beam phase corrections use the same sign as `image_points1`. Common TX/
meteor phase cancels in the normalized inter-receiver signature comparison.
No phase unwrapping, sky-position choice, or interferometer alias selection is
done here. Array aliases with identical responses remain indistinguishable.

Native grouping forms local phase-compatible components, then uses RANSAC
with quadratic range and corresponding Doppler. Links require squared
phase-signature coherence >=0.65 and separation <=50 ms (including missing
echoes during five-beam cycling). Strong links are merged first; overlapping
components need majority phase consistency to prevent a single outlier from
bridging them. Tests cover indistinguishable radial tracks, common pulse
phase, a bridging outlier and 32-ms measurement gaps.

Sequential fragments can be joined across gaps up to 150 ms only when their
joint range/Doppler fit and independently extrapolated receiver phases agree.
Each of the 21 baselines is fitted directly as wrapped phasors over the adjacent
0.12-second endpoints, searching rates from -300 to 300 rad/s in 2 rad/s steps.
Endpoint fits must have total coherence weight >=7 and weighted phase agreement
>=0.85 at the gap midpoint. Robust radial trimming retains at least 90% of the
combined points and 80% of each fragment. Tests include missing-cycle bridges
and a different direction that must not be joined. This is grouping consistency,
not pulse-to-pulse Doppler refinement or a sky-position solution.

The first production integration retains the existing SNR>7, |radial speed|>
3 km/s and PMSE-range screening. It does NOT yet claim recovery of weak edges
or low-radial-speed meteors. It removes the legacy 300-point truncation, but
fails explicitly above 16384 points. Multi-peak production detection is also
not enabled; it still groups the single peak already stored per pulse.

Detection fields and event keys are unchanged. An independent atomic HDF5
checkpoint advances only after a complete ten-second window; failed writes
do not advance it, and duplicate records on replay are tolerated. Batch tails
are included and clipped to half-open windows. As in the existing detector,
tracks crossing ten-second boundaries are not reconciled yet. Calibration/
raw-data failures stop progress rather than silently falling back to phase-free
grouping. No raw voltages or extra phase arrays are written to live metadata.

Build the shared library (`--features static-hdf5` for the receiver), run
`tests/check_phase_ffi.py`, then `replay_phase.py MF RAW START END OUTPUT.h5`
for explicit <=10-second windows. `plot_phase_replay.py` renders comparisons.
Only after real-data checks, `bash receiver/install_grouping_rust.sh enable`
installs a drop-in and restarts the clustering service alone; `rollback` removes
it. The native cut-filter library is required for its amplitude-return ABI.

### Station deployment, 2026-11-07

Enabled on Syowa at 16:17 UTC from deployment commit `519c110` (main `26fb5f5`).
The running clustering process loaded both native libraries and wrote a new
detection at sample 1794066354365992, then checkpointed through 15:46 UTC.
Acquisition was not restarted. Real-window comparisons, phase ABI checks,
metadata-write tests, and the stored two-track regression passed before enable.
Five additional inspected windows retained seven groups and all previously
eligible cut beams, with 300 selected points versus 311 in the old grouping.
This small validation sample does not establish catalogue completeness.

The systemd drop-in persists across restarts. To revert only grouping, run
`bash receiver/install_grouping_rust.sh rollback` from the station checkout.
The separate hourly shadow timer is not the live grouping service. Inspect
`logs/pansy_cluster_mf.log` and the atomic checkpoint
`~/.local/state/pansy_receiver/cluster_phase_v1.h5` for forward progress.

### Low-latency chain

Meteor search consumes completed TX scanner windows directly, selecting mode
ID 1. It no longer waits for a closed mesomode block or a six-minute file-age
margin. The separate mesomode/xc path retains whole closed blocks; its former
20-minute delay is replaced by a two-second margin behind the scan checkpoint.
Six MPI search workers share disjoint one-second chunks, with a maximum
60-second input span per commit. HDF5 MF reads/writes use a shared/exclusive
lock because adjacent chunks can occupy the same file. Completed cycles run
again immediately; idle/error polling is five seconds.

Search, grouping, cut extraction and fitting checkpoint completed INPUT, not
the last successfully detected meteor. This matters for ST-mode intervals,
rejected events and windows without detections. Cuts include the final partial
minute. Fitting no longer skips one second after its last output. Failed
reads/writes hold back progress; existing output keys are safe to replay.

Persistent HDF5 checkpoints are under `~/.local/state/pansy_receiver/`:
`mf_complete_v1.h5`, `cluster_phase_v1.h5`, `cut_complete_v1.h5`, and
`fit_complete_v1.h5`. `latest` is the exclusive next input sample for the last
three, while search stores its inclusive completed sample. The TX scanner's
existing completion record is under `~/.local/state/pansy-receiver/`.
Search also mirrors its frontier to `/tmp/meteor_mf_complete.h5` for older
operational readers. Persistent state takes priority after reboot.

`bash receiver/install_low_latency.sh STAGE` restarts one named processing
service with a ten-second stop limit; it cannot restart acquisition. Search
uses one BLAS/OpenMP thread per MPI worker. Rust performs the matched filtering
and interferometric consensus; Python still handles orchestration and metadata.
Replay of missing output can resume from a deliberately rewound checkpoint,
but stop the affected consumer first and verify the requested interval remains
inside the raw ringbuffer. Scientific reprocessing with changed algorithms
should use separate output metadata, not mix replacement detections into the
live channel. Ringbuffer recovery is not a substitute for checking write errors.

## Experimental weak-track and stationary-layer replay (2026-12-04)

The production entry point and defaults are unchanged. The new
`pansy_consensus_phase_sensitive` entry point is **offline only**; no service,
checkpoint, or production metadata writer selects it. It first groups strong
seeds with the existing phase-aware algorithm, retains tracks with resolved
radial motion, and then searches unassigned observations for weak-only tracks.
Weak-only tracks require at least eight seeds above 4.77 dB, twelve supporting
points above 3.01 dB, and 0.12 s duration. Existing strong-seed tracks keep their
original support and duration requirements, allowing short visible pieces to
be reconciled before the motion check. Neither a fixed minimum Doppler nor a
blanket crowded-range exclusion is applied in the experimental replay.

A separate range-motion check compares the first and last thirds of a track.
It requires observed displacement larger than a 0.15 km allowance plus twice
the detrended range MADs, and agreement with the mean endpoint Doppler within
that allowance plus 0.75 km/s times the separation. These are provisional
engineering gates, not calibrated statistical confidence limits. They target
stationary-layer Doppler sidelobes that can satisfy the joint range/Doppler fit
within its range tolerance. Near-transverse meteors with unresolved range
motion can also fail; independent angular-motion evidence is still needed.

Build and replay a saved phase window, from the repository root:

```bash
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --lib
conda run -n base python meteor/consensus/replay_sensitive.py INPUT.h5 OUTPUT.h5
```

The output contains baseline and experimental track labels, SNR in dB, profile
settings and overlap counts. Existing output is never overwritten. This replay
uses only the observations with saved receiver amplitudes and cannot recover
phase for discarded input points. Its production-prefilter comparison therefore
cannot reproduce the complete occupied-range histogram or independently check
raw TX quality. The baseline is a recomputation on this available subset, not
an assertion about what the live pipeline wrote.

Validation performed locally:

- Synthetic regressions recover a coherent 5.44 dB track missed by the original
  seed threshold, retain an accelerating track and a weak track alongside a
  stronger stationary layer, and reject a stationary Doppler sidelobe, isolated
  spikes, unresolved motion, and one fixed random-clutter realization. These
  are algorithm checks, not a measured false-alarm rate or raw-noise injection.
- Five saved station phase windows retain all six baseline tracks with resolved
  range motion. A seventh baseline candidate (10 points, 0.144 s) is rejected:
  its endpoint-thirds median range displacement is zero despite approximately
  -3.11 km/s Doppler. Its physical classification remains unverified. These
  previously selected windows provide no evidence of an increased real meteor
  yield. Across the five windows, 300 assigned points become 290; no new points
  are assigned in this sample.

Remaining end-to-end limits found in the current pipeline:

- Search metadata stores only the strongest range/Doppler cell per pulse, so a
  weaker head echo can be hidden behind a stronger PMSE return. Candidate
  extraction must retain multiple peaks and preserve their receiver amplitudes
  to evaluate this failure mode properly; the existing peak diagnostic API is
  available but is not wired into production search metadata.
- Grouping input currently requires SNR above 8.45 dB, absolute radial Doppler
  above 3 km/s, and removes crowded range bands before native RANSAC.
- Cut extraction requires at least five detections in one beam. The initial
  cut fit skips events with peak SNR below 13.01 dB and images only pulses above
  9.54 dB. Improving grouping alone cannot remove those downstream losses.

Before live adoption, replay representative **raw** windows with annotated weak
head echoes, PMSE, and noise, including realistic complex-noise injections,
beam changes, missed pulses and simultaneous targets. Measure recovery and
false positives together, then test downstream cuts and fits with uncertainty
and quality checks. Reprocessing must use separate metadata, not replace live
records or rewind operational checkpoints implicitly.

A bounded live metadata inspection ending at 2026-12-04 11:28:51 UTC found
6,240 pulse maxima in 10 seconds. All already exceeded the existing 8.45 dB
grouping gate (observed minimum 10.83 dB), and 4,949 had absolute Doppler at or
below 3 km/s. This is not a labelled PMSE sample, but it shows why lowering the
point gate alone cannot recover hidden weaker targets during this interval:
only the strongest cell was retained. The deployed receiver checkout was at
`3e4d454`; it differs from local main and was inspected without pulling,
installing code, or restarting services.

### Native raw multi-candidate experiment

`raw_sensitive` performs calibration, optional noise-relative signal injection,
matched filtering, stationary-echo subtraction, multiple-peak extraction,
phase correction, motion checks, and RANSAC entirely in Rust. Python's
`export_raw_replay.py` only copies existing Digital RF samples, MF metadata and
calibration datasets into a bounded HDF5 input (at most one second). Raw data
should remain on the receiver; transfer only compact result files.

The extra branch fits/subtracts at most four strong near-stationary code echoes
from a voltage copy (independent complex coefficients per receiver, searching
one sample either side of the coarse gate). It then removes decoded DC and
retains up to four distinct maxima per pulse, alongside the original maximum.
The original voltage/filter branch is unchanged. This is an exploratory CLEAN
and projection experiment, not a validated model of distributed PMSE.
Suppression can attenuate slow meteors, and peak scores are **excess over the
legacy median**, not calibrated SNR or independent frequency-cell tests.

```bash
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --bin raw_sensitive
conda run -n base python meteor/consensus/export_raw_replay.py /tmp/replay-input.h5
meteor/consensus/target/release/raw_sensitive /tmp/replay-input.h5 /tmp/replay-result.h5
meteor/consensus/target/release/raw_sensitive /tmp/replay-input.h5 /tmp/replay-injected.h5 --inject 0.15
meteor/consensus/target/release/raw_sensitive --synthetic /tmp/replay-synthetic.h5
```

The optional injection is a -20 km/s track starting at 105 km, with amplitude
relative to each receiver's tail-voltage RMS. It is inserted into the raw
voltage in Rust, with the measured TX waveform and inverse phase correction.
Tail RMS is not a validated noise calibration and the injection amplitude is
not a claim of absolute SNR. The two detector paths see the same injected
voltage. Unmodified replays require the native single-peak range and Doppler
to match the saved live MF metadata; mismatches fail the replay.

Run only in an isolated Git checkout with a separate Cargo target directory,
low scheduling priority, bounded runtime, and a one-CPU limit. Do not change
production services, installed libraries, raw-data retention, or checkpoints.

### Recorded-voltage trial and native angular audit

A receiver-side trial on 2026-12-04 used 600 pulses (0.9584 s span). Native
range/Doppler and saved peak-score parity checks passed on the unmodified
recording. Rust DSP took 5.45 s; end-to-end wall time was 6.13 s under a one-CPU
quota, with 115 MiB peak resident memory. This is **not real-time on one core**.
The installed processing services, libraries, metadata and checkpoints were not
changed. Only the compact HDF5 results were transferred off the receiver.

Adding the same -20 km/s signal to that recording gives the following unique
pulse support. A matched point must be within 0.6 km of the injected range and
3 km/s of its Doppler. Count each TX sample once, even if alternative peaks are
assigned to several tracks. These are injected-observation recovery counts,
not detected-meteor counts or a measured catalogue completeness. Both selectors
were rerun on the same one-second excerpt; the live grouping queue normally
uses a longer window, so this baseline does not reproduce its full temporal
context or occupied-range histogram. Downstream cut extraction and fitting
were not exercised, and their existing weak-event screens remain in place.

| Injection amplitude relative to tail RMS | Baseline unique pulses | Experimental unique pulses |
| --- | ---: | ---: |
| -16.48 dB | 0 | 54 |
| -12.04 dB | 58 | 399 |
| -7.96 dB | 515 | 569 |

The weakest injection is fragmented into multiple tracks; stronger injections
also produce alternative-peak tracks. A perfect duplicate-peak regression is
covered, but the real broad/noisy peak duplicates are **not solved**. Raw track
counts must not be interpreted as additional meteors. The no-injection replay
contains three short baseline candidates and four experimental candidates
around 86–89 km; their physical classifications are unverified. More candidates
alone are not evidence of improved discrimination against PMSE.

`audit_sensitive` performs unique-pulse accounting and a separate angular-motion
diagnostic entirely in Rust. It fits wrapped receiver-baseline phase rates,
then fits their horizontal spatial gradient using the seven module positions.
This avoids needing an absolute grating-lobe direction for the rate diagnostic.
For near-zenith views, range times horizontal direction-cosine rate estimates a
transverse speed lower bound. Small vertical module separations are ignored;
this is not a full 3D inversion or a calibrated speed uncertainty.

```bash
cargo build --locked --release --manifest-path meteor/consensus/Cargo.toml --bin audit_sensitive
meteor/consensus/target/release/audit_sensitive RESULT.h5 AUDIT.h5
```

The provisional audit requires twelve points, 0.12 s span, four baseline phase
coherences of at least 0.5, a spatial phase-rate RMS at most 5 rad/s, and apparent
speed at least 10 km/s. It flags three of the four no-injection experimental
tracks as not passing; one still passes and remains ambiguous. Thus this audit
**does not establish reliable PMSE rejection**. A synthetic near-transverse
head echo passes despite low radial speed, while a slowly advecting layer does
not. Further work needs physically calibrated angular/trajectory consistency,
realistic beam-dependent injections, labelled PMSE/noise intervals and robust
handling of competing peaks before a production selection change.

## Live shadow detector v2

The new `select_sensitive` stage proposes strong- and weak-seed tracks without
requiring radial displacement first. This allows nearly transverse echoes to
be tested using angular motion. It consolidates competing peaks only when
shared pulses agree in range, Doppler and receiver phase, choosing one point
per pulse in a merged track. Distinct phase directions remain separate.

For each proposal, phase intercepts are fitted independently for each beam.
Circular phase-rate aliases are resolved jointly through the known array
geometry. Parameters are fitted on each beam's early pulses and checked on its
later pulses, explicitly comparing moving and stationary phase models. A
separate range/Doppler model trained on the first two thirds predicts the last
third against a stationary-range null. These are internal prediction checks
on RANSAC-selected data, not independent statistical significance tests.

Selection uses provisional engineering gates:

- At least 12 points, 0.12 s span, and three later phase-test points.
- A radial candidate needs at least 10 km/s radial motion, later-pulse median
  range prediction error at most 0.75 km and improvement over stationary range
  by more than 0.15 km, plus phase prediction at least 0.5.
- An angular candidate needs at least four coherent baselines, phase-rate
  residual at most 3 rad/s, later-pulse phase prediction at least 0.6 and
  improvement over the stationary model by at least 0.1, with approximate
  apparent speed between 10 and 100 km/s. The upper gate is a test limit,
  not a physical assertion about all meteors.
- Other proposals retain explicit unresolved, stationary-compatible or
  phase-inconsistent reason codes. Accepted objects are still **candidates**.

Tests include stationary beam-dependent phase offsets, a low-radial-speed
transverse head echo, weak radial motion, competing Doppler peaks and distinct
simultaneous directions. The original saved background excerpt has no accepted
v2 head candidates; injections are retained. The weakest injection is still
fragmented. Residual range/Doppler aliases can remain, so accepted counts are
not calibrated meteor yields. Those limitations prevent interpreting raw proposal counts as meteor yields.
The sampled shadow remains a diagnostic; the independently deduplicated
supplement described below now feeds the normal processing stream.

### Operating the shadow test

`receiver/install_sensitive_shadow.sh enable` installs only
`pansy-sensitive-shadow.service` and its timer. It samples one second of latest
completed MF/raw overlap, then waits 60 seconds after completion before the
next run. Every fifth completed run adds a separate control injection, rotating
through the three tested amplitude levels. All DSP, injection, grouping and
selection are Rust; Python only reads/writes files and launches processes.

Results are isolated under `/media/analysis/shadow/pansy_detection_v2`, in UTC-day
folders, with separate candidate and selection HDF5 files. The state sidecar
advances only after the run and any scheduled control finish. Unchanged input
is not read again; empty MF intervals wait without completing a run. Complete
candidate files can be retried after selection failure without rereading raw
voltage. Original science metadata, checkpoints, installed libraries and
acquisition services are not modified. The baseline stored in candidate files
is a one-second replay and lacks the full live grouping-window context.

The service is capped at half a CPU, 1 GiB RAM and 55 seconds per invocation,
with lowest CPU/I/O priority. Raw inputs use the service's temporary runtime
directory, removed on exit; only compact results persist. Results older than
72 hours are expired only by this test's exact filename pattern. The real MF
writer lock is shared (PrivateTmp must remain false), and service writes are
restricted to its result directory, runtime directory and the MF lock file.

Build on a Linux analysis host using `receiver/package_sensitive_shadow.sh`
inside an isolated Git checkout. The binaries record the pinned source commit
and are delivered through Git with SHA-256 checksums; do not install a compiler
or copy source into the receiver production checkout for this test.

```bash
systemctl --user status pansy-sensitive-shadow.timer
journalctl --user -u pansy-sensitive-shadow.service -n 80 --no-pager
bash receiver/install_sensitive_shadow.sh disable
```

Disabling stops only the test timer and test worker and preserves results.


## Continuous supplemental detection

As of 2026-12-07, `PANSY_SENSITIVE_DETECTION=1` enables the native supplement
inside `cluster_mf.py`. Every completed ten-second search window is inspected,
including a one-second lookback to join boundary events. The established strong
selection runs first. A cheap Rust range/Doppler trigger then requests bounded
one-second raw replays for weak moving proposals. Rust performs stationary-code
subtraction, multiple-peak search, phase/motion validation and duplicate checks.
Python copies arrays, launches binaries and serializes the existing metadata
payload. The grouping completion checkpoint advances only after both stages
finish; a failed replay is retried instead of silently skipped.

Raw replay and the production search must use identical float32 voltage gains:
`sqrt(power[0]) / sqrt(power[channel])`, with both square roots evaluated before
division. Rewriting this as `sqrt(power[0] / power[channel])` is not bit-equivalent.
On the 2026-12-07 16:07 UTC input it moved three receiver gains by one ULP,
turning two almost tied Doppler cells into an exact tie; the replay selected
0 m/s instead of the saved +1557 m/s coarse bin and correctly failed its strict
comparison, holding grouping/cut/fit progress. The native replay and raw RTI
now share the production-order calibration helper and a bit-pattern regression
test. Validation tolerances and the fail-closed completion checkpoint are not
relaxed to work around calibration differences.

Accepted additions use the normal `detections` metadata channel and the normal
voltage cutter. The cutter waits two seconds behind grouping to accommodate
bounded backdated starts. Native `xhat` coefficients follow the legacy mean-pulse
epoch convention; longer tracks include a zero cubic term. Duplicate checks
include nearby non-overlapping segments along an existing moving trajectory.
Compact publication evidence is saved in `/media/analysis/sensitive_detection`.
No injected or synthetic record can produce a publication payload.

The 2026-12-07 00:30–00:35 UTC replay retained all 18 existing records, added two
separate moving tracks and saved voltage cuts for both. Their peak excess SNRs
were approximately 10.4 and 6.8 dB. Neither addition has production observations
within half a second, so these examples are not extensions of existing tracks.
This is a demonstrated gain on that interval, not an overall recall or
false-alarm measurement. The weak-event downstream trajectory-fit thresholds
remain separate from detection and raw-cut retention.

The supplement rejects its stationary-compatible and phase-inconsistent
proposals. It does not blanket-remove existing detections. `vet_strong` is a
separate conservative stationary-layer audit and is not enabled in production.

Build the Linux package with `receiver/package_sensitive_detection.sh` and
deliver its committed artifacts through Git. Validate in an isolated output
channel using `meteor/consensus/validate_sensitive_pipeline.py`, then enable
with `receiver/install_sensitive_detection.sh enable PACKAGE VALIDATION`.
The installer verifies binary checksums and requires recovered detections and
voltage cuts in the validation summary. `disable` restores the established
strong-only path. Acquisition services are not restarted.

### Adoption status and required comparison (2026-12-08)

The supplemental production switch was disabled on 2026-12-08 after the
calibration/replay failure described above. The established detector remains
the live writer; the supplemental detector must stay in isolated replay/shadow
outputs until a stronger comparison is reviewed. Fixing a replay error is not
itself permission or evidence to enable the supplement.

A read-only audit of 2026-12-07 09:00–16:07:10 UTC found 1,150 established
detection records and 131 supplemental records, with voltage cuts for all 131.
The additional records span 0.12–0.824 seconds (median 0.168 seconds). This is
an 11.4% record-count increase, not an independently measured true-meteor recall
gain. In particular, one-second raw replay windows and duplicate suppression
do not by themselves prove that fragments of one physical meteor are counted
only once. Longer recovered durations are not an adoption requirement; more
genuine weak short arcs are welcome.

Before adoption, run both configurations on exactly the same held-out real
voltage intervals and record their source revisions, binary checksums,
calibration, raw sample intervals and exposure. Include weak heads, strong
heads, continuous multi-second arcs crossing replay/grouping/beam boundaries,
near-transverse tracks, crowded PMSE, stationary layers, transmitter-off
intervals, missing samples and phase jumps. Choose the holdout intervals before
tuning and retain rejected proposals as well as accepted records for review.

The comparison must report:

- Independently reviewed genuine recoveries, false positives and missed
  established meteors per equal observing exposure. Extra record IDs alone are
  not a success metric.
- Fragments and duplicate counts per physical meteor, including one arc seen
  across several windows or both strong/weak branches. Count that meteor once.
  Also measure false merges of genuinely separate nearby/crossing meteors.
  Keep weak short meteors; do not demand longer durations or reject them merely
  for being shorter than the established detections.
- Quality of phase/motion fits and downstream cut/fit availability, not merely
  successful writes to the detection channel.
- Wall time versus observed time, CPU/memory/I/O, worst-case lag, checkpoint
  progress, retry behavior and numerical agreement with the established MF.

Replay the exact calibration-stall input and test interrupted/retried windows,
quiet data, corrupt inputs and unavailable storage. Numerical/scientific
validation failures must remain explicit; never inflate tolerances or skip a
failed interval just to make the progress clock look current.

Only a reviewed real-data improvement without unacceptable regressions,
followed by a sustained resource-bounded shadow trial, supports a production
decision. Correct encounter identity must be demonstrated across window
boundaries, not inferred from a short synthetic component test. Extending arc
duration or stitching every fragment into one stored track is not required,
provided multiple fragments do not inflate physical-meteor counts. Retain the
established path as a reversible rollback and do not reset live checkpoints to
hide backlog or restart acquisition as part of detector adoption.

`raw_rti` reconstructs all range profiles for one pulse per beam in each 32 ms
batch, independently of track selection. `overlay_rti` adds the existing and
newly published tracks, and `detection-rti-plot` renders the comparison. Gray
means no valid sampled raw pulse; white means power below the displayed lower
limit. Unmarked signal is not automatically a missed meteor. Scientific arrays
and provenance are stored in HDF5; figures contain only scientific labels.

### Short-arc investigation (2026-12-09; isolated trial)

An exhaustive replay of 00:30–00:35 UTC on 2026-12-07 covered 72.600 seconds
of acquired mesomode pulses in 127 overlapping replay frames. This is a tuning
interval, not a held-out validation sample. The v2 selector rejected promising
7-, 9- and 8-pulse moving proposals at 00:32:01.605, 00:32:36.942 and
00:32:41.637 UTC because of its global 12-point / 0.12-second requirement.
The first proposal also has only three/four pulses per beam, below the default
five-pulse cutter threshold. Their identity as genuine meteors and overall
false-positive changes still require review; component counts are not recall.

`select_sensitive --short-arc-trial` tests a separate short radial path with at
least six points, 0.06 seconds, four strong seeds, two held-out phase points,
10–100 km/s radial motion, held-out range error at most 0.3 km and at least
0.3 km improvement over stationary range, and phase prediction at least 0.70.
`validate_sensitive_pipeline.py --short-arc-trial` also preserves voltage for
supported beams with two pulses. Neither option changes production defaults.
`reselect_cached.py CACHE NEW_OUTPUT` applies this trial to exactly the same
cached candidate frames and then runs isolated cutting, without recomputing DSP.

`weak_trigger --unseen-metadata ROOT` is another optional comparison: it checks
whether the established stream actually contains a moving proposal rather than
assuming bright proposals are already covered. It lowers the radial trigger
gate to 3 km/s but still requires resolved range motion, so it does not establish
coverage of transverse meteors. Use `--exhaustive` when auditing trigger misses.

The frozen-cache comparison completed all 127 frames: the trial has ten
additional records relative to the 18 established records, versus five for
the default exhaustive supplement. All ten have isolated voltage cuts,
including the three short proposals above. Overlapping accepted components
are not independent meteors: default/trial counts are 6/14 nonbaseline
components. Stationary-compatible and phase-inconsistent component counts
remain 180 and 25. The trial used 24.273 CPU seconds and a 445.1 MiB memory
peak including isolated cutting. These are development results on the tuning
interval, not a measured recall gain or authorization for adoption. The two
other newly retained short candidates at 00:32:43.443 and 00:32:49.008 UTC
and existing angular candidates especially need false-positive review.

Pulse-coverage correction: the exporter is conditional on existing MF batches;
"exhaustive" bypasses trigger/selection gates but does not independently search
the continuous raw stream for missing mode-index entries. Its exposure is the
represented indexed-pulse exposure, not total raw recording exposure. In the
00:32:00.833597–00:32:01.793597 example, 400 pulses represent 640 ms out of
a 960 ms span; ten 32 ms intervals have no replayed profile. Read-only checks
confirm continuous raw receiver and TX-reference samples over
00:32:01.5–00:32:01.8, including the plotted event. Missing indexed batches are
not evidence of raw recording loss. The profile plot now masks these intervals
in blue instead of stretching the preceding profile across them, and masks
track interpolation there too. Unindexed raw pulses need independent mode/code
identification before claiming a complete raw-stream recall audit.

The independent native scanner subsequently found 62 full-code-verified cycles
in the frozen two-second TX interval, preserving all 42 indexed cycles and
recovering 20 omitted cycles. It validates all twenty pulse codes, not merely
the AA boundary. In the short-arc example, independently scanning TX increases
the replay from 400 to 620 pulses. The nine-point head then has moving phase
prediction 0.720 versus 0.234 for stationary phase; the older incomplete replay
gave 0.799. The short-arc phase gate was retuned to 0.70 using this training
case before the fixed 09:00–09:05 UTC held-out comparison was rerun. Range,
seed, phase-test and stationary-range advantage requirements are unchanged.

The v3.1 profile leaves angular-only proposals unresolved during adoption and
keeps the established detector as the primary path. A phase-aware HDF5 encounter
book extends support for suppressed fragments across windows, uses exact shared
TX pulses to identify overlapping arcs, and retains distinct phase directions.
Tests cover multi-second arcs, moving wrapped phases, five interleaved beams,
restarts, real gaps and simultaneous distinct record keys. Metadata writes
precede encounter-state commits, staged on the destination filesystem.
