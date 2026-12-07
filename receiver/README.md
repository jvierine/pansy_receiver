# PANSY receiver user services

## Rustplotlib monitor

The public monitor uses a 24-hour window and the existing RVD Rustplotlib/WASM
components and metadata feeds. It does not load historical GIFs or Matplotlib
plot images. Native axis decorations use the existing cached RVD frame service;
all plot data rendering stays in the browser.

`pansy-status-plot.service` now runs `python3 -u -m monitor.publish`, exporting
read-only source telemetry and `ops_status.json` at the existing 1 KiB/s transfer
cap. It does not restart/control acquisition or process complex spectra. The
legacy `python/obsolete/status_plot.py` remains available for historical/manual
use, but is not the live publisher. Update only this unit, never run the full receiver installer
to deploy the monitor.

Seven zenith-only receiver calibrations are computed on the analysis host by
the existing `pansy-rvd-sky-noise.service`, independently of the all-beam RVD
fits. Displayed system temperature is measured dense zenith noise power divided
by fitted gain; it includes sky plus receiver temperature. The separately
reported `Trec` is a model-fit offset, not measured `Tsys`. Absolute Kelvin
calibration remains provisional because of guard-bin colored-noise response.
The displayed data cover 24 hours; fitting retains its existing 72-hour window
to sample sky modulation. No heavy sky convolution runs on Syowa or the web host.

Web deployment: commit/push, pull into the web-host checkout, then run
`bash scripts/install_receiver_monitor_web.sh`. It installs scripts before HTML
and retains a dated HTML backup. The archive animation publisher explicitly
uses `--skip-animations` and does not transfer old GIFs in that mode; existing
historical files are not deleted.

This directory contains the user-space systemd services for running the PANSY
receiver and processing chain on `syowa-meteor`.

The service set includes:

- `pansy-uhd-rx.service`: runs `pansy_uhd_rx`
- `pansy-uhd-watchdog.service`: restarts the receiver if Digital RF output or
  phase metadata stalls or jumps
- `pansy-delete-old-rf.service`: deletes old `rf*.h5` files under
  `/media/archive/ch*`
- `pansy-find-mode-starts.service`: runs `find_mode_starts.py`
- `pansy-status-plot.service`: runs `python3 -u -m monitor.publish`
- `pansy-mesomode-boundary.service`: runs `mesomode_boundary.py`
- `pansy-cluster-mf.service`: runs `cluster_mf.py`
- `pansy-quick-search-meteor.service`: runs
  `mpirun -np 6 python3 quick_search_meteor.py`
- `pansy-meso-xc.service`: runs `python3 -m python.obsolete.meso_xc`, the
  retired XC2 producer; disabled by default. Historical XC2 data and its readers remain available. An intentional installer rollback
  requires `PANSY_ENABLE_LEGACY_XC=1`; routine installation must not re-enable it.
  The live spectra producer is the separately managed `pansy-pmse-sparse.service`.
- `pansy-tx-xphase.service`: runs `tx_xphase.py`
- `pansy-cut-meteors.service`: runs `cut_meteors.py`
- `pansy-process-cut-meteor.service`: runs
  `mpirun -np 2 python3 process_cut_meteor.py`

The status monitor reads completed compressed-spectra metadata, including empty
noise-only modes, instead of using XC2 for its live PMSE panel or processing lag.
Its archive path can be overridden with `PANSY_PMSE_SPARSE_METADATA`. The panel
shows only retained zenith detections (peak SNR in dB); blank cells are not zero
power. Missing cells and NaNs use the colorbar's zero-level color for display
only; no zero-valued measurements are inserted. It does not read complex-voltage
arrays or change acquisition. Do not run
the full installer just to update this panel: restart only the status service.

Install or update on the receiver computer with:

```bash
cd /home/radar/src/git/pansy_receiver
bash receiver/install_user_service.sh
```

The installer writes the default configuration to:

```bash
~/.config/pansy-receiver/pansy-receiver.env
```

The installer also writes log rotation config to:

```bash
/etc/logrotate.d/pansy-receiver
```

The watchdog checks `ch000` through `ch007` under `/media/archive` every
10 seconds. One `pansy_uhd_rx` process owns all four USRPs and all eight
channels. If any channel is stale, the watchdog stops that combined receiver,
verifies that it has exited, waits 15 seconds for every UHD device session to
close, and then starts all receivers together. The receiver binary also treats
a stall in any individual stream as a failure of the combined receiver,
allowing systemd to reopen every
USRP and channel together instead of restarting one channel with an unrelated
phase. It measures transmit-pulse
cross-phase only at sample indices identified as mesosphere mode (`id=1`) in
the TX metadata. A phase jump larger than the configured threshold triggers
the same full receiver restart. Every
watchdog restart is recorded in
`~/.local/state/pansy-receiver/receiver_restart.json`; phase validation waits
90 seconds and only accepts a mesosphere-mode transmit pulse whose TX metadata
and raw voltage were both captured after that timestamp.
If the initial three phase-recovery attempts fail, the watchdog continues with
one full receiver restart every 10 minutes until a fresh TX pulse matches the
known-good phase pattern. It no longer leaves a bad phase state running
indefinitely after exhausting the initial retry burst.

The mode finder keeps its independent raw-voltage scan cursor in
`~/.local/state/pansy-receiver/find_mode_starts.json`. The cursor advances for
every completed window, including windows with no recognized transmit mode,
so transmitter-off intervals do not create an ever-growing rescan backlog.
The cross-phase monitor similarly tracks progress in
`~/.local/state/pansy-receiver/tx_xphase.json`, stays behind the TX metadata
writer, and computes one cross-phase sample only from a confirmed mesosphere
mode (`id=1`) pulse.

Useful commands:

```bash
systemctl --user --no-pager --type=service --state=running | grep pansy
systemctl --user status pansy-uhd-rx.service
systemctl --user status pansy-uhd-watchdog.service
journalctl --user -u pansy-quick-search-meteor.service -f
journalctl --user -u pansy-uhd-rx.service -f
journalctl --user -u pansy-uhd-watchdog.service -f
ls -lh /home/radar/src/git/pansy_receiver/logs
tail -f /home/radar/src/git/pansy_receiver/logs/pansy_uhd_rx.service.log
tail -f /home/radar/src/git/pansy_receiver/logs/pansy_uhd_watchdog.log
tail -f /home/radar/src/git/pansy_receiver/logs/pansy_quick_search_meteor.log
```

## Weak-meteor live shadow test

The optional `pansy-sensitive-shadow.timer` samples live data using the native
Rust multi-candidate detector and later-pulse motion checks. It writes only to
`/media/analysis/shadow/pansy_detection_v2`; the current detector remains the
reference. Install from an isolated checkout containing the checksum-verified
Linux replay package with `bash receiver/install_sensitive_shadow.sh enable`.
Disable only this test with `bash receiver/install_sensitive_shadow.sh disable`.
See `meteor/consensus/README.md` for algorithm, sampling limits and controls.

Deployment was verified on 2026-12-04 in the isolated checkout
`/home/radar/src/pansy-sensitive-shadow-20261204`, using Git package tag
`shadow/2026-12-04/sensitive-v2-linux-rootfix`. The unit sets
`PANSY_PROCESSING_REPO_OVERRIDE` so the shared receiver configuration cannot
redirect the test into the production checkout. The numerical package records
its own source commit in each result. The production checkout remained at
`3e4d454` and its receiver/search/grouping/fit services stayed active.

Repeated live samples completed and advanced the state sidecar. A separate
fixed-sample control completed under the same CPU/memory limits and retained
181 unique injected-target pulse observations compared with zero for the
baseline. That is a single controlled recovery example, not a measured real
meteor yield or a validated false-alarm rate. The timer remains enabled for
ongoing sampled testing; inspect both accepted and rejected candidates before
considering a production replacement.


## Continuous weak-head recovery

The 2026-12-07 deployment enables `PANSY_SENSITIVE_DETECTION=1` in the production
`main` checkout. The grouping service keeps its established strong detections
and runs native triggering, bounded raw replay, phase/motion selection and
deduplication before advancing each completion checkpoint. Accepted additions
flow into the existing detection metadata and voltage cutter. A five-minute
recorded comparison added two separate moving tracks to 18 existing records,
and both additions reached voltage cuts. This is an interval-specific result.

Use `receiver/package_sensitive_detection.sh` to build a checksum-verified Linux
package, deploy through Git, and use `receiver/install_sensitive_detection.sh`
to enable or disable it. The installer requires an isolated end-to-end
validation containing both new detections and saved cuts. Inspect
`SENSITIVE_WINDOW` and `SENSITIVE_ADDED` in the grouping log and verify the cut
checkpoint continues to advance. The former sampled shadow test remains
separate and must not be used as a production-yield count.
