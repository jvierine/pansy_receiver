// web/transfer.mjs
function age(iso, now = Date.now()) {
  const seconds = (now - Date.parse(iso)) / 1e3;
  if (!Number.isFinite(seconds)) return "unknown";
  if (seconds < -120) return "clock ahead";
  const m = Math.max(0, Math.floor(seconds / 60));
  return m < 1 ? "<1 min" : m < 60 ? m + " min" : Math.floor(m / 60) + " h " + m % 60 + " min";
}
function transferState(c) {
  const code = c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code;
  const last = code == null ? "No result" : Number(code) === 0 ? "OK" : Number(code) === 30 ? "Timed out (30)" : "Failed (" + code + ")";
  return last + (c.rsync_active ? " \xB7 " + (Number(code) > 0 ? "retry active" : "running") : "");
}
function transferSummary(report, previous, now = Date.now()) {
  const channels = report.channels || [];
  const updated = Date.parse(report.generated_utc);
  const stale = !Number.isFinite(updated) || now - updated > 15 * 6e4 || updated > now + 12e4;
  const failures = channels.filter((c) => Number(c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code) > 0).length;
  const comparable = previous && Date.parse(previous.generated_utc) < updated;
  const moved = channels.filter((c) => Date.parse(c.newest_entry_utc) > Date.parse(previous?.channels?.find((p) => p.channel === c.channel)?.newest_entry_utc));
  const latest = channels.map((c) => Date.parse(c.newest_entry_utc)).filter(Number.isFinite);
  const lag = latest.length ? now - Math.max(...latest) : Infinity;
  const state = stale ? "Report delayed" : !latest.length ? "No records" : failures ? "Transfer errors" : lag > 36e5 ? "Data delayed" : comparable && moved.length ? "New data received" : "Last transfers checked";
  const detail = comparable ? moved.length ? moved.length + (moved.length === 1 ? " channel" : " channels") + " advanced since previous report" : "No newer records since previous report" : "";
  return { warning: stale || failures > 0 || lag > 36e5, text: [state, failures ? failures + " of " + channels.length + " last attempts failed" : "", detail, "report age " + age(report.generated_utc, now)].filter(Boolean).join(" \xB7 ") };
}
var newestFirst = (frames) => [...frames].sort((a, b) => b.epoch_unix_s - a.epoch_unix_s);

// web/meteor_beam_contours.mjs
var beamContours = { "-10": [[[-2.37, -3.25], [-2.25, -3.3], [-2, -3.39], [-1.75, -3.44], [-1.5, -3.44], [-1.25, -3.39], [-1, -3.26], [-0.98, -3.25], [-0.83, -3], [-0.81, -2.75], [-0.88, -2.5], [-1, -2.26], [-1.01, -2.25], [-1.19, -2], [-1.25, -1.92], [-1.39, -1.75], [-1.5, -1.62], [-1.61, -1.5], [-1.75, -1.35], [-1.85, -1.25], [-2, -1.1], [-2.1, -1], [-2.25, -0.86], [-2.39, -0.75], [-2.5, -0.65], [-2.71, -0.5], [-2.75, -0.47], [-3, -0.35], [-3.25, -0.32], [-3.5, -0.46], [-3.53, -0.5], [-3.67, -0.75], [-3.73, -1], [-3.75, -1.25], [-3.72, -1.5], [-3.65, -1.75], [-3.56, -2], [-3.5, -2.14], [-3.44, -2.25], [-3.28, -2.5], [-3.25, -2.54], [-3.06, -2.75], [-3, -2.81], [-2.78, -3], [-2.75, -3.02], [-2.5, -3.18], [-2.37, -3.25]], [[3.64, -3.25], [3.75, -3.31], [4, -3.33], [4.14, -3.25], [4.25, -3.14], [4.31, -3], [4.34, -2.75], [4.3, -2.5], [4.25, -2.37], [4.18, -2.25], [4, -2], [4, -2], [3.75, -1.87], [3.5, -1.97], [3.49, -2], [3.39, -2.25], [3.35, -2.5], [3.36, -2.75], [3.43, -3], [3.5, -3.12], [3.64, -3.25]], [[0.58, -2.25], [0.75, -2.35], [1, -2.39], [1.25, -2.28], [1.28, -2.25], [1.49, -2], [1.5, -1.99], [1.63, -1.75], [1.75, -1.51], [1.75, -1.5], [1.82, -1.25], [1.86, -1], [1.86, -0.75], [1.83, -0.5], [1.76, -0.25], [1.75, -0.22], [1.64, 0], [1.51, 0.25], [1.5, 0.27], [1.33, 0.5], [1.25, 0.6], [1.13, 0.75], [1, 0.9], [0.9, 1], [0.75, 1.16], [0.66, 1.25], [0.5, 1.4], [0.39, 1.5], [0.25, 1.63], [0.11, 1.75], [0, 1.85], [-0.2, 2], [-0.25, 2.05], [-0.5, 2.22], [-0.58, 2.25], [-0.75, 2.35], [-1, 2.39], [-1.25, 2.29], [-1.28, 2.25], [-1.49, 2], [-1.5, 1.99], [-1.63, 1.75], [-1.75, 1.51], [-1.75, 1.5], [-1.82, 1.25], [-1.86, 1], [-1.86, 0.75], [-1.83, 0.5], [-1.76, 0.25], [-1.75, 0.22], [-1.64, 0], [-1.51, -0.25], [-1.5, -0.27], [-1.33, -0.5], [-1.25, -0.6], [-1.13, -0.75], [-1, -0.9], [-0.9, -1], [-0.75, -1.16], [-0.66, -1.25], [-0.5, -1.4], [-0.39, -1.5], [-0.25, -1.63], [-0.1, -1.75], [0, -1.85], [0.2, -2], [0.25, -2.05], [0.5, -2.22], [0.58, -2.25]], [[2.71, 0.5], [2.75, 0.47], [3, 0.35], [3.25, 0.32], [3.5, 0.46], [3.53, 0.5], [3.67, 0.75], [3.74, 1], [3.75, 1.25], [3.72, 1.5], [3.65, 1.75], [3.56, 2], [3.5, 2.14], [3.44, 2.25], [3.28, 2.5], [3.25, 2.54], [3.06, 2.75], [3, 2.81], [2.78, 3], [2.75, 3.02], [2.5, 3.18], [2.38, 3.25], [2.25, 3.31], [2, 3.39], [1.75, 3.44], [1.5, 3.45], [1.25, 3.39], [1, 3.26], [0.99, 3.25], [0.83, 3], [0.81, 2.75], [0.88, 2.5], [1, 2.27], [1.01, 2.25], [1.19, 2], [1.25, 1.92], [1.39, 1.75], [1.5, 1.63], [1.62, 1.5], [1.75, 1.35], [1.85, 1.25], [2, 1.1], [2.11, 1], [2.25, 0.86], [2.39, 0.75], [2.5, 0.65], [2.71, 0.5]], [[-3.99, 2], [-3.75, 1.87], [-3.5, 1.97], [-3.48, 2], [-3.39, 2.25], [-3.35, 2.5], [-3.35, 2.75], [-3.42, 3], [-3.5, 3.14], [-3.63, 3.25], [-3.75, 3.32], [-4, 3.34], [-4.15, 3.25], [-4.25, 3.14], [-4.31, 3], [-4.33, 2.75], [-4.29, 2.5], [-4.25, 2.38], [-4.18, 2.25], [-4, 2], [-3.99, 2]], [[-2.39, 14.25], [-2.25, 14.19], [-2, 14.1], [-1.75, 14.05], [-1.5, 14.05], [-1.25, 14.12], [-1, 14.25], [-1, 14.25], [-0.85, 14.5], [-0.82, 14.75], [-0.89, 15], [-1, 15.25], [-1, 15.25], [-1.17, 15.5], [-1.25, 15.6], [-1.37, 15.75], [-1.5, 15.92], [-1.57, 16], [-1.75, 16.2], [-1.79, 16.25], [-2, 16.47], [-2.03, 16.5], [-2.25, 16.71], [-2.29, 16.75], [-2.5, 16.94], [-2.59, 17], [-2.75, 17.13], [-2.97, 17.25], [-3, 17.27], [-3.25, 17.32], [-3.44, 17.25], [-3.5, 17.22], [-3.66, 17], [-3.75, 16.81], [-3.77, 16.75], [-3.8, 16.5], [-3.79, 16.25], [-3.76, 16], [-3.75, 15.97], [-3.68, 15.75], [-3.58, 15.5], [-3.5, 15.32], [-3.46, 15.25], [-3.29, 15], [-3.25, 14.95], [-3.07, 14.75], [-3, 14.68], [-2.79, 14.5], [-2.75, 14.47], [-2.5, 14.31], [-2.39, 14.25]], [[3.64, 14.25], [3.75, 14.18], [4, 14.15], [4.19, 14.25], [4.25, 14.3], [4.35, 14.5], [4.39, 14.75], [4.36, 15], [4.27, 15.25], [4.25, 15.29], [4.09, 15.5], [4, 15.6], [3.75, 15.72], [3.5, 15.55], [3.48, 15.5], [3.4, 15.25], [3.36, 15], [3.37, 14.75], [3.44, 14.5], [3.5, 14.39], [3.64, 14.25]], [[0.63, 15.25], [0.75, 15.17], [1, 15.12], [1.25, 15.23], [1.26, 15.25], [1.48, 15.5], [1.5, 15.53], [1.62, 15.75], [1.75, 16], [1.75, 16], [1.82, 16.25], [1.88, 16.5], [1.9, 16.75], [1.88, 17], [1.82, 17.25], [1.75, 17.49], [1.74, 17.5], [1.61, 17.75], [1.5, 17.96], [1.47, 18], [1.29, 18.25], [1.25, 18.3], [1.08, 18.5], [1, 18.6], [0.86, 18.75], [0.75, 18.87], [0.62, 19], [0.5, 19.13], [0.37, 19.25], [0.25, 19.36], [0.09, 19.5], [0, 19.59], [-0.2, 19.75], [-0.25, 19.8], [-0.5, 19.98], [-0.54, 20], [-0.75, 20.12], [-1, 20.18], [-1.25, 20.08], [-1.31, 20], [-1.5, 19.78], [-1.52, 19.75], [-1.65, 19.5], [-1.75, 19.3], [-1.77, 19.25], [-1.84, 19], [-1.89, 18.75], [-1.9, 18.5], [-1.88, 18.25], [-1.82, 18], [-1.75, 17.79], [-1.73, 17.75], [-1.6, 17.5], [-1.5, 17.32], [-1.45, 17.25], [-1.27, 17], [-1.25, 16.97], [-1.06, 16.75], [-1, 16.67], [-0.84, 16.5], [-0.75, 16.41], [-0.59, 16.25], [-0.5, 16.15], [-0.33, 16], [-0.25, 15.92], [-0.06, 15.75], [0, 15.69], [0.24, 15.5], [0.25, 15.49], [0.5, 15.31], [0.63, 15.25]], [[3.07, 18], [3.25, 17.96], [3.36, 18], [3.5, 18.06], [3.65, 18.25], [3.75, 18.45], [3.77, 18.5], [3.81, 18.75], [3.81, 19], [3.79, 19.25], [3.75, 19.43], [3.73, 19.5], [3.64, 19.75], [3.53, 20], [3.5, 20.05], [3.37, 20.25], [3.25, 20.42], [3.18, 20.5], [3, 20.68], [2.92, 20.75], [2.75, 20.88], [2.58, 21], [2.5, 21.05], [2.25, 21.16], [2.01, 21.25], [2, 21.25], [1.75, 21.29], [1.5, 21.28], [1.35, 21.25], [1.25, 21.22], [1, 21.05], [0.95, 21], [0.84, 20.75], [0.84, 20.5], [0.92, 20.25], [1, 20.08], [1.04, 20], [1.21, 19.75], [1.25, 19.7], [1.41, 19.5], [1.5, 19.38], [1.62, 19.25], [1.75, 19.09], [1.84, 19], [2, 18.82], [2.08, 18.75], [2.25, 18.58], [2.34, 18.5], [2.5, 18.35], [2.64, 18.25], [2.75, 18.16], [3, 18.01], [3.07, 18]], [[-4.06, 19.75], [-4, 19.69], [-3.75, 19.59], [-3.53, 19.75], [-3.5, 19.79], [-3.44, 20], [-3.4, 20.25], [-3.39, 20.5], [-3.43, 20.75], [-3.5, 20.92], [-3.56, 21], [-3.75, 21.16], [-4, 21.23], [-4.25, 21.11], [-4.33, 21], [-4.42, 20.75], [-4.43, 20.5], [-4.37, 20.25], [-4.26, 20], [-4.25, 19.98], [-4.06, 19.75]], [[15.93, -3.5], [16, -3.5], [16.05, -3.5], [16.25, -3.47], [16.5, -3.37], [16.66, -3.25], [16.75, -3.11], [16.79, -3], [16.79, -2.75], [16.75, -2.63], [16.7, -2.5], [16.56, -2.25], [16.5, -2.17], [16.37, -2], [16.25, -1.85], [16.16, -1.75], [16, -1.57], [15.93, -1.5], [15.75, -1.31], [15.69, -1.25], [15.5, -1.06], [15.43, -1], [15.25, -0.84], [15.14, -0.75], [15, -0.63], [14.8, -0.5], [14.75, -0.46], [14.5, -0.34], [14.25, -0.32], [14, -0.45], [13.96, -0.5], [13.82, -0.75], [13.75, -0.99], [13.75, -1], [13.74, -1.25], [13.75, -1.36], [13.77, -1.5], [13.83, -1.75], [13.92, -2], [14, -2.17], [14.04, -2.25], [14.21, -2.5], [14.25, -2.56], [14.42, -2.75], [14.5, -2.83], [14.7, -3], [14.75, -3.04], [15, -3.2], [15.08, -3.25], [15.25, -3.33], [15.5, -3.42], [15.75, -3.49], [15.93, -3.5]], [[21.43, -3.25], [21.5, -3.31], [21.75, -3.4], [22, -3.35], [22.11, -3.25], [22.25, -3], [22.25, -2.98], [22.26, -2.75], [22.25, -2.72], [22.18, -2.5], [22.05, -2.25], [22, -2.17], [21.82, -2], [21.75, -1.95], [21.5, -1.9], [21.38, -2], [21.25, -2.18], [21.23, -2.25], [21.19, -2.5], [21.19, -2.75], [21.24, -3], [21.25, -3.02], [21.43, -3.25]], [[18.17, -2.25], [18.25, -2.31], [18.5, -2.41], [18.75, -2.42], [19, -2.29], [19.03, -2.25], [19.24, -2], [19.25, -1.98], [19.37, -1.75], [19.5, -1.5], [19.5, -1.5], [19.57, -1.25], [19.6, -1], [19.6, -0.75], [19.57, -0.5], [19.5, -0.26], [19.5, -0.25], [19.37, 0], [19.25, 0.22], [19.23, 0.25], [19.05, 0.5], [19, 0.56], [18.84, 0.75], [18.75, 0.85], [18.6, 1], [18.5, 1.11], [18.35, 1.25], [18.25, 1.35], [18.08, 1.5], [18, 1.57], [17.79, 1.75], [17.75, 1.79], [17.5, 1.99], [17.48, 2], [17.25, 2.17], [17.1, 2.25], [17, 2.32], [16.75, 2.41], [16.5, 2.41], [16.26, 2.25], [16.25, 2.24], [16.07, 2], [16, 1.92], [15.92, 1.75], [15.8, 1.5], [15.75, 1.37], [15.72, 1.25], [15.68, 1], [15.68, 0.75], [15.72, 0.5], [15.75, 0.37], [15.79, 0.25], [15.91, 0], [16, -0.17], [16.05, -0.25], [16.23, -0.5], [16.25, -0.53], [16.44, -0.75], [16.5, -0.82], [16.67, -1], [16.75, -1.08], [16.92, -1.25], [17, -1.32], [17.19, -1.5], [17.25, -1.55], [17.48, -1.75], [17.5, -1.77], [17.75, -1.97], [17.8, -2], [18, -2.15], [18.17, -2.25]], [[20.5, 0.5], [20.5, 0.5], [20.75, 0.37], [21, 0.31], [21.25, 0.39], [21.37, 0.5], [21.5, 0.68], [21.53, 0.75], [21.59, 1], [21.6, 1.25], [21.58, 1.5], [21.53, 1.75], [21.5, 1.84], [21.44, 2], [21.32, 2.25], [21.25, 2.36], [21.16, 2.5], [21, 2.69], [20.95, 2.75], [20.75, 2.94], [20.67, 3], [20.5, 3.12], [20.3, 3.25], [20.25, 3.28], [20, 3.39], [19.75, 3.47], [19.6, 3.5], [19.5, 3.52], [19.25, 3.52], [19.11, 3.5], [19, 3.48], [18.75, 3.35], [18.62, 3.25], [18.5, 3.03], [18.49, 3], [18.49, 2.75], [18.5, 2.72], [18.59, 2.5], [18.73, 2.25], [18.75, 2.22], [18.92, 2], [19, 1.9], [19.13, 1.75], [19.25, 1.62], [19.36, 1.5], [19.5, 1.36], [19.61, 1.25], [19.75, 1.11], [19.88, 1], [20, 0.89], [20.17, 0.75], [20.25, 0.68], [20.5, 0.5]], [[13.49, 2], [13.5, 1.99], [13.75, 1.87], [14, 1.98], [14.01, 2], [14.11, 2.25], [14.16, 2.5], [14.15, 2.75], [14.09, 3], [14, 3.16], [13.89, 3.25], [13.75, 3.34], [13.5, 3.35], [13.31, 3.25], [13.25, 3.19], [13.17, 3], [13.14, 2.75], [13.19, 2.5], [13.25, 2.33], [13.3, 2.25], [13.49, 2]], [[-1.91, -21.25], [-1.75, -21.27], [-1.5, -21.27], [-1.37, -21.25], [-1.25, -21.22], [-1, -21.07], [-0.93, -21], [-0.81, -20.75], [-0.81, -20.5], [-0.89, -20.25], [-1, -20.03], [-1.02, -20], [-1.19, -19.75], [-1.25, -19.67], [-1.39, -19.5], [-1.5, -19.36], [-1.6, -19.25], [-1.75, -19.07], [-1.82, -19], [-2, -18.81], [-2.06, -18.75], [-2.25, -18.57], [-2.33, -18.5], [-2.5, -18.35], [-2.63, -18.25], [-2.75, -18.15], [-3, -18.01], [-3.06, -18], [-3.25, -17.96], [-3.36, -18], [-3.5, -18.07], [-3.64, -18.25], [-3.75, -18.46], [-3.76, -18.5], [-3.8, -18.75], [-3.81, -19], [-3.78, -19.25], [-3.75, -19.39], [-3.72, -19.5], [-3.63, -19.75], [-3.52, -20], [-3.5, -20.03], [-3.35, -20.25], [-3.25, -20.39], [-3.15, -20.5], [-3, -20.65], [-2.89, -20.75], [-2.75, -20.86], [-2.54, -21], [-2.5, -21.02], [-2.25, -21.14], [-2, -21.23], [-1.91, -21.25]], [[3.65, -21], [3.75, -21.09], [4, -21.16], [4.25, -21.08], [4.32, -21], [4.42, -20.75], [4.44, -20.5], [4.38, -20.25], [4.27, -20], [4.25, -19.96], [4.07, -19.75], [4, -19.68], [3.75, -19.6], [3.56, -19.75], [3.5, -19.84], [3.46, -20], [3.42, -20.25], [3.43, -20.5], [3.48, -20.75], [3.5, -20.8], [3.65, -21]], [[0.61, -20], [0.75, -20.09], [1, -20.15], [1.25, -20.06], [1.3, -20], [1.5, -19.79], [1.52, -19.75], [1.66, -19.5], [1.75, -19.32], [1.77, -19.25], [1.85, -19], [1.89, -18.75], [1.91, -18.5], [1.88, -18.25], [1.82, -18], [1.75, -17.78], [1.74, -17.75], [1.6, -17.5], [1.5, -17.33], [1.45, -17.25], [1.27, -17], [1.25, -16.97], [1.06, -16.75], [1, -16.68], [0.83, -16.5], [0.75, -16.42], [0.58, -16.25], [0.5, -16.17], [0.32, -16], [0.25, -15.93], [0.04, -15.75], [0, -15.71], [-0.25, -15.51], [-0.27, -15.5], [-0.5, -15.34], [-0.68, -15.25], [-0.75, -15.2], [-1, -15.15], [-1.25, -15.25], [-1.25, -15.25], [-1.48, -15.5], [-1.5, -15.52], [-1.62, -15.75], [-1.75, -15.99], [-1.75, -16], [-1.83, -16.25], [-1.88, -16.5], [-1.9, -16.75], [-1.88, -17], [-1.82, -17.25], [-1.75, -17.49], [-1.74, -17.5], [-1.61, -17.75], [-1.5, -17.95], [-1.47, -18], [-1.29, -18.25], [-1.25, -18.3], [-1.08, -18.5], [-1, -18.59], [-0.85, -18.75], [-0.75, -18.86], [-0.61, -19], [-0.5, -19.11], [-0.35, -19.25], [-0.25, -19.35], [-0.07, -19.5], [0, -19.57], [0.23, -19.75], [0.25, -19.77], [0.5, -19.95], [0.61, -20]], [[2.97, -17.25], [3, -17.27], [3.25, -17.32], [3.44, -17.25], [3.5, -17.22], [3.66, -17], [3.75, -16.8], [3.76, -16.75], [3.79, -16.5], [3.79, -16.25], [3.75, -16], [3.75, -15.99], [3.68, -15.75], [3.58, -15.5], [3.5, -15.34], [3.45, -15.25], [3.28, -15], [3.25, -14.96], [3.06, -14.75], [3, -14.7], [2.77, -14.5], [2.75, -14.48], [2.5, -14.33], [2.36, -14.25], [2.25, -14.2], [2, -14.12], [1.75, -14.07], [1.5, -14.06], [1.25, -14.12], [1, -14.24], [0.99, -14.25], [0.83, -14.5], [0.8, -14.75], [0.87, -15], [0.98, -15.25], [1, -15.28], [1.16, -15.5], [1.25, -15.63], [1.35, -15.75], [1.5, -15.94], [1.56, -16], [1.75, -16.22], [1.78, -16.25], [2, -16.48], [2.02, -16.5], [2.25, -16.72], [2.28, -16.75], [2.5, -16.94], [2.59, -17], [2.75, -17.13], [2.97, -17.25]], [[-4.1, -15.5], [-4, -15.61], [-3.75, -15.72], [-3.5, -15.54], [-3.48, -15.5], [-3.42, -15.25], [-3.39, -15], [-3.4, -14.75], [-3.47, -14.5], [-3.5, -14.45], [-3.71, -14.25], [-3.75, -14.22], [-4, -14.18], [-4.16, -14.25], [-4.25, -14.32], [-4.35, -14.5], [-4.39, -14.75], [-4.36, -15], [-4.28, -15.25], [-4.25, -15.3], [-4.1, -15.5]], [[-19.55, -3.5], [-19.5, -3.51], [-19.25, -3.52], [-19.13, -3.5], [-19, -3.48], [-18.75, -3.36], [-18.62, -3.25], [-18.5, -3.05], [-18.48, -3], [-18.48, -2.75], [-18.5, -2.7], [-18.57, -2.5], [-18.72, -2.25], [-18.75, -2.2], [-18.9, -2], [-19, -1.88], [-19.12, -1.75], [-19.25, -1.6], [-19.34, -1.5], [-19.5, -1.34], [-19.59, -1.25], [-19.75, -1.09], [-19.86, -1], [-20, -0.87], [-20.15, -0.75], [-20.25, -0.66], [-20.48, -0.5], [-20.5, -0.48], [-20.75, -0.36], [-21, -0.31], [-21.25, -0.4], [-21.35, -0.5], [-21.5, -0.73], [-21.51, -0.75], [-21.57, -1], [-21.59, -1.25], [-21.56, -1.5], [-21.51, -1.75], [-21.5, -1.79], [-21.42, -2], [-21.3, -2.25], [-21.25, -2.33], [-21.13, -2.5], [-21, -2.66], [-20.92, -2.75], [-20.75, -2.91], [-20.64, -3], [-20.5, -3.1], [-20.27, -3.25], [-20.25, -3.26], [-20, -3.37], [-19.75, -3.46], [-19.55, -3.5]], [[-13.99, -3.25], [-13.75, -3.39], [-13.5, -3.39], [-13.28, -3.25], [-13.25, -3.22], [-13.16, -3], [-13.15, -2.75], [-13.2, -2.5], [-13.25, -2.37], [-13.32, -2.25], [-13.5, -2.01], [-13.51, -2], [-13.75, -1.87], [-14, -1.95], [-14.03, -2], [-14.13, -2.25], [-14.19, -2.5], [-14.19, -2.75], [-14.13, -3], [-14, -3.24], [-13.99, -3.25]], [[-17.1, -2.25], [-17, -2.32], [-16.75, -2.42], [-16.5, -2.42], [-16.26, -2.25], [-16.25, -2.25], [-16.07, -2], [-16, -1.91], [-15.92, -1.75], [-15.81, -1.5], [-15.75, -1.34], [-15.73, -1.25], [-15.69, -1], [-15.69, -0.75], [-15.73, -0.5], [-15.75, -0.41], [-15.81, -0.25], [-15.92, 0], [-16, 0.15], [-16.07, 0.25], [-16.24, 0.5], [-16.25, 0.52], [-16.45, 0.75], [-16.5, 0.81], [-16.68, 1], [-16.75, 1.07], [-16.93, 1.25], [-17, 1.32], [-17.2, 1.5], [-17.25, 1.55], [-17.48, 1.75], [-17.5, 1.77], [-17.75, 1.97], [-17.79, 2], [-18, 2.16], [-18.16, 2.25], [-18.25, 2.32], [-18.5, 2.42], [-18.75, 2.44], [-19, 2.3], [-19.03, 2.25], [-19.23, 2], [-19.25, 1.98], [-19.37, 1.75], [-19.49, 1.5], [-19.5, 1.47], [-19.56, 1.25], [-19.59, 1], [-19.59, 0.75], [-19.55, 0.5], [-19.5, 0.3], [-19.48, 0.25], [-19.36, 0], [-19.25, -0.2], [-19.22, -0.25], [-19.04, -0.5], [-19, -0.55], [-18.83, -0.75], [-18.75, -0.84], [-18.59, -1], [-18.5, -1.1], [-18.34, -1.25], [-18.25, -1.34], [-18.07, -1.5], [-18, -1.57], [-17.79, -1.75], [-17.75, -1.79], [-17.5, -1.99], [-17.48, -2], [-17.25, -2.17], [-17.1, -2.25]], [[-14.82, 0.5], [-14.75, 0.45], [-14.5, 0.33], [-14.25, 0.32], [-14, 0.46], [-13.97, 0.5], [-13.83, 0.75], [-13.77, 1], [-13.75, 1.25], [-13.78, 1.5], [-13.85, 1.75], [-13.94, 2], [-14, 2.14], [-14.06, 2.25], [-14.22, 2.5], [-14.25, 2.54], [-14.44, 2.75], [-14.5, 2.81], [-14.72, 3], [-14.75, 3.03], [-15, 3.19], [-15.1, 3.25], [-15.25, 3.32], [-15.5, 3.41], [-15.75, 3.48], [-15.98, 3.5], [-16, 3.5], [-16.02, 3.5], [-16.25, 3.47], [-16.5, 3.37], [-16.66, 3.25], [-16.75, 3.11], [-16.8, 3], [-16.8, 2.75], [-16.75, 2.61], [-16.71, 2.5], [-16.56, 2.25], [-16.5, 2.16], [-16.38, 2], [-16.25, 1.84], [-16.18, 1.75], [-16, 1.55], [-15.95, 1.5], [-15.75, 1.29], [-15.71, 1.25], [-15.5, 1.04], [-15.45, 1], [-15.25, 0.82], [-15.16, 0.75], [-15, 0.62], [-14.82, 0.5]], [[-21.8, 2], [-21.75, 1.96], [-21.5, 1.89], [-21.35, 2], [-21.25, 2.11], [-21.2, 2.25], [-21.15, 2.5], [-21.14, 2.75], [-21.19, 3], [-21.25, 3.15], [-21.33, 3.25], [-21.5, 3.4], [-21.75, 3.47], [-22, 3.4], [-22.14, 3.25], [-22.25, 3], [-22.24, 2.75], [-22.16, 2.5], [-22.04, 2.25], [-22, 2.2], [-21.8, 2]]], "-3": [[[-0.09, -1], [0, -1.06], [0.25, -1.18], [0.5, -1.23], [0.75, -1.2], [1, -1.01], [1.01, -1], [1.1, -0.75], [1.12, -0.5], [1.08, -0.25], [1, -0.01], [1, 0], [0.85, 0.25], [0.75, 0.39], [0.66, 0.5], [0.5, 0.67], [0.42, 0.75], [0.25, 0.89], [0.09, 1], [0, 1.06], [-0.25, 1.18], [-0.5, 1.23], [-0.75, 1.2], [-1, 1.01], [-1.01, 1], [-1.1, 0.75], [-1.12, 0.5], [-1.08, 0.25], [-1, 0.01], [-1, 0], [-0.85, -0.25], [-0.75, -0.39], [-0.66, -0.5], [-0.5, -0.67], [-0.42, -0.75], [-0.25, -0.89], [-0.09, -1]], [[0.02, 16.5], [0.25, 16.4], [0.5, 16.34], [0.75, 16.37], [0.94, 16.5], [1, 16.56], [1.09, 16.75], [1.14, 17], [1.13, 17.25], [1.06, 17.5], [1, 17.66], [0.95, 17.75], [0.8, 18], [0.75, 18.07], [0.6, 18.25], [0.5, 18.36], [0.35, 18.5], [0.25, 18.58], [0.02, 18.75], [0, 18.76], [-0.25, 18.88], [-0.5, 18.93], [-0.75, 18.9], [-0.98, 18.75], [-1, 18.72], [-1.1, 18.5], [-1.15, 18.25], [-1.12, 18], [-1.06, 17.75], [-1, 17.61], [-0.94, 17.5], [-0.79, 17.25], [-0.75, 17.2], [-0.58, 17], [-0.5, 16.91], [-0.32, 16.75], [-0.25, 16.69], [0, 16.51], [0.02, 16.5]], [[18.14, -1.25], [18.25, -1.26], [18.3, -1.25], [18.5, -1.19], [18.71, -1], [18.75, -0.92], [18.81, -0.75], [18.82, -0.5], [18.78, -0.25], [18.75, -0.16], [18.68, 0], [18.54, 0.25], [18.5, 0.3], [18.34, 0.5], [18.25, 0.6], [18.09, 0.75], [18, 0.83], [17.78, 1], [17.75, 1.02], [17.5, 1.15], [17.25, 1.24], [17.1, 1.25], [17, 1.26], [16.97, 1.25], [16.75, 1.17], [16.57, 1], [16.5, 0.86], [16.46, 0.75], [16.45, 0.5], [16.49, 0.25], [16.5, 0.22], [16.59, 0], [16.73, -0.25], [16.75, -0.28], [16.93, -0.5], [17, -0.58], [17.17, -0.75], [17.25, -0.82], [17.49, -1], [17.5, -1.01], [17.75, -1.14], [18, -1.23], [18.14, -1.25]], [[-0.01, -18.75], [0, -18.75], [0.25, -18.87], [0.5, -18.93], [0.75, -18.9], [0.98, -18.75], [1, -18.73], [1.11, -18.5], [1.15, -18.25], [1.13, -18], [1.06, -17.75], [1, -17.61], [0.94, -17.5], [0.78, -17.25], [0.75, -17.2], [0.58, -17], [0.5, -16.92], [0.31, -16.75], [0.25, -16.7], [0, -16.52], [-0.04, -16.5], [-0.25, -16.41], [-0.5, -16.35], [-0.75, -16.38], [-0.95, -16.5], [-1, -16.56], [-1.1, -16.75], [-1.15, -17], [-1.13, -17.25], [-1.06, -17.5], [-1, -17.66], [-0.95, -17.75], [-0.8, -18], [-0.75, -18.06], [-0.59, -18.25], [-0.5, -18.35], [-0.34, -18.5], [-0.25, -18.57], [-0.01, -18.75]], [[-17.13, -1.25], [-17, -1.26], [-16.96, -1.25], [-16.75, -1.17], [-16.58, -1], [-16.5, -0.85], [-16.47, -0.75], [-16.46, -0.5], [-16.49, -0.25], [-16.5, -0.23], [-16.6, 0], [-16.74, 0.25], [-16.75, 0.27], [-16.93, 0.5], [-17, 0.57], [-17.18, 0.75], [-17.25, 0.81], [-17.49, 1], [-17.5, 1.01], [-17.75, 1.14], [-18, 1.24], [-18.11, 1.25], [-18.25, 1.26], [-18.31, 1.25], [-18.5, 1.19], [-18.7, 1], [-18.75, 0.91], [-18.8, 0.75], [-18.82, 0.5], [-18.77, 0.25], [-18.75, 0.18], [-18.67, 0], [-18.53, -0.25], [-18.5, -0.29], [-18.33, -0.5], [-18.25, -0.59], [-18.09, -0.75], [-18, -0.83], [-17.77, -1], [-17.75, -1.02], [-17.5, -1.15], [-17.25, -1.24], [-17.13, -1.25]]] };

// web/lib/interactive_series.js?v=mobile-1
import init, { SeriesView, PlotViewport } from "../pkg/releases/b176bfd865b75a9a/rustplotlib_web.js";
var PlotControlGroup = class {
  element = document.createElement("div");
  members = /* @__PURE__ */ new Set();
  buttons = /* @__PURE__ */ new Map();
  mode = "scroll";
  constructor() {
    this.element.className = "rustplotlib-controls";
    this.element.setAttribute("role", "toolbar");
    this.element.setAttribute("aria-label", "Plot navigation");
    this.element.style.cssText = "display:flex;gap:5px;align-items:center;flex-wrap:wrap;margin:5px 0;font:12px system-ui";
    const button = (text, action) => {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = text;
      b.onclick = action;
      this.element.append(b);
      return b;
    };
    for (const [mode, label] of [["scroll", "Scroll"], ["zoom", "Zoom"], ["pan", "Pan"]]) this.buttons.set(mode, button(label, () => this.setMode(mode)));
    button("+", () => this.zoom(0.7)).setAttribute("aria-label", "Zoom in");
    button("\u2212", () => this.zoom(1 / 0.7)).setAttribute("aria-label", "Zoom out");
    button("Reset view", () => this.reset());
    const help = document.createElement("span");
    help.textContent = "Scroll page normally \xB7 select Zoom/Pan to drag";
    help.style.cssText = "color:var(--muted,#526b7d);font-size:11px";
    this.element.append(help);
    this.setMode("scroll");
  }
  add(member) {
    this.members.add(member);
    member.modeChanged(this.mode);
    return () => this.members.delete(member);
  }
  setMode(mode) {
    this.mode = mode;
    for (const [key2, b] of this.buttons) b.setAttribute("aria-pressed", String(key2 === mode));
    this.members.forEach((m) => m.modeChanged(mode));
  }
  reset() {
    this.setMode("scroll");
    this.members.forEach((m) => {
      m.viewport.reset();
      m.changed();
    });
  }
  zoom(factor) {
    this.members.forEach((m) => {
      m.viewport.zoom(0.5, 0.5, factor);
      m.changed();
    });
  }
};
function bindPlotNavigation(options) {
  const { canvas, viewport, controls, point, changed, box } = options, abort = new AbortController(), signal = abort.signal;
  let drag;
  const cancel = () => {
    if (drag && canvas.hasPointerCapture(drag.id)) canvas.releasePointerCapture(drag.id);
    drag = void 0;
    box?.();
  };
  const remove = controls.add({ viewport, changed, modeChanged(mode) {
    cancel();
    canvas.style.touchAction = mode === "scroll" ? "pan-y pinch-zoom" : "none";
    canvas.style.cursor = mode === "pan" ? "grab" : mode === "zoom" ? "crosshair" : "auto";
  } });
  canvas.addEventListener("wheel", (e) => {
    if (controls.mode === "scroll") return;
    e.preventDefault();
    const [x, y] = point(e);
    viewport.zoom(x, y, Math.exp(Math.max(-1, Math.min(1, e.deltaY * 2e-3))));
    changed();
  }, { passive: false, signal });
  canvas.addEventListener("dblclick", (e) => {
    e.preventDefault();
    controls.reset();
  }, { signal });
  canvas.addEventListener("keydown", (e) => {
    if (e.key === "Escape" || e.key === "Home") {
      e.preventDefault();
      controls.reset();
    }
  }, { signal });
  canvas.addEventListener("pointerdown", (e) => {
    if (e.button !== 0 || controls.mode === "scroll") return;
    e.preventDefault();
    const [x, y] = point(e);
    drag = { id: e.pointerId, x, y, lastX: x, lastY: y, pan: controls.mode === "pan" || e.shiftKey };
    canvas.setPointerCapture(e.pointerId);
  }, { signal });
  canvas.addEventListener("pointermove", (e) => {
    const d = drag;
    if (!d || d.id !== e.pointerId) return;
    const [x, y] = point(e);
    if (d.pan) {
      viewport.pan(d.lastX - x, d.lastY - y);
      d.lastX = x;
      d.lastY = y;
      changed();
    } else box?.([d.x, d.y, x, y]);
  }, { signal });
  canvas.addEventListener("pointerup", (e) => {
    const d = drag;
    if (!d || d.id !== e.pointerId) return;
    const [x, y] = point(e);
    cancel();
    if (!d.pan) {
      if (Math.abs(x - d.x) + Math.abs(y - d.y) > 0.015) {
        viewport.zoom_box(d.x, d.y, x, y);
        changed();
      } else options.select?.(x, y);
    }
  }, { signal });
  canvas.addEventListener("pointercancel", cancel, { signal });
  canvas.addEventListener("lostpointercapture", cancel, { signal });
  return () => {
    cancel();
    remove();
    abort.abort();
  };
}
var ready;
var fontReady;
function loadPlotFont() {
  return fontReady ??= new FontFace("RustplotlibPagella", `url("${new URL("../fonts/texgyrepagella-regular.otf", import.meta.url)}")`).load().then((font) => {
    document.fonts.add(font);
  }).catch((error) => {
    fontReady = void 0;
    throw error;
  });
}
var InteractiveSeriesPlot = class _InteractiveSeriesPlot {
  constructor(root, spec, height, controls) {
    this.root = root;
    this.spec = spec;
    this.height = height;
    this.specJSON = JSON.stringify(spec);
    const group = controls || new PlotControlGroup();
    const stage = document.createElement("div");
    stage.style.cssText = "position:relative;background:white;";
    this.canvas.style.cssText = "display:block;width:100%";
    this.canvas.tabIndex = 0;
    this.box.style.cssText = "position:absolute;display:none;pointer-events:none;border:1px dashed #12669a;background:#12669a22";
    this.colorButton.type = "button";
    this.colorButton.setAttribute("aria-label", "Adjust color limits");
    this.colorButton.title = "Adjust color limits";
    this.colorButton.style.cssText = "position:absolute;z-index:2;border:0;background:transparent;padding:0;cursor:pointer";
    this.colorButton.onclick = () => this.editColors(stage);
    stage.append(this.canvas, this.box, this.colorButton);
    root.replaceChildren(...controls ? [stage] : [group.element, stage]);
    this.view = new SeriesView(this.canvas);
    this.observer = new ResizeObserver(() => this.schedule());
    this.observer.observe(root);
    const point = (e) => {
      const r = this.canvas.getBoundingClientRect();
      return [Math.max(0, Math.min(1, (e.clientX - r.left - this.rect[0]) / this.rect[2])), Math.max(0, Math.min(1, 1 - (e.clientY - r.top - this.rect[1]) / this.rect[3]))];
    };
    this.unbind = bindPlotNavigation({ canvas: this.canvas, viewport: this.viewport, controls: group, point, changed: () => this.draw(), box: (b) => {
      if (!b) {
        this.box.style.display = "none";
        return;
      }
      const [x0, y0, x, y] = b;
      Object.assign(this.box.style, { display: "block", left: this.rect[0] + Math.min(x, x0) * this.rect[2] + "px", top: this.rect[1] + (1 - Math.max(y, y0)) * this.rect[3] + "px", width: Math.abs(x - x0) * this.rect[2] + "px", height: Math.abs(y - y0) * this.rect[3] + "px" });
    } });
    this.draw();
  }
  viewport = new PlotViewport();
  canvas = document.createElement("canvas");
  view;
  observer;
  rect = [0, 0, 1, 1];
  box = document.createElement("div");
  unbind;
  pending = 0;
  specJSON;
  colorButton = document.createElement("button");
  editor;
  colorOverride;
  static async mount(root, spec, options = {}) {
    ready ??= init().catch((error) => {
      ready = void 0;
      throw error;
    });
    await Promise.all([ready, loadPlotFont()]);
    return new _InteractiveSeriesPlot(root, spec, options.height || 300, options.controls);
  }
  setHeight(height) {
    this.height = height;
    this.schedule();
  }
  setSpec(spec) {
    if (this.colorOverride) {
      spec = { ...spec, ...spec.field ? { field: { ...spec.field, limits: this.colorOverride } } : {}, ...spec.sky ? { sky: { ...spec.sky, limits: this.colorOverride } } : {} };
    }
    const next = JSON.stringify(spec);
    if (next === this.specJSON) return;
    this.spec = spec;
    this.specJSON = next;
    this.draw();
  }
  editColors(stage) {
    this.editor?.remove();
    const editor = document.createElement("div");
    this.editor = editor;
    editor.setAttribute("role", "dialog");
    editor.setAttribute("aria-label", "Color limits");
    editor.style.cssText = "position:absolute;right:10px;top:20px;z-index:5;display:grid;gap:10px;padding:14px;background:white;color:#172134;border:1px solid #9baab5;border-radius:5px;box-shadow:0 3px 15px #0003;font:14px system-ui";
    const limits = Array.from(this.view.color_limits()), inputs = [], outputs = [];
    for (const [i, name] of ["Minimum value", "Maximum value"].entries()) {
      const label = document.createElement("label"), input = document.createElement("input"), output = document.createElement("output");
      label.textContent = name + " ";
      input.type = "range";
      input.setAttribute("aria-label", name);
      const logarithmic = this.spec.sky?.paper_style;
      input.min = String(logarithmic ? limits[0] / 10 : Math.min(0, limits[0] * 2));
      input.max = String(logarithmic ? limits[1] * 2 : Math.max(30, limits[1] * 2));
      input.step = logarithmic ? String(limits[0] / 10) : "0.1";
      input.value = String(limits[i]);
      output.value = String(limits[i]);
      input.style.display = "block";
      label.append(input, output);
      editor.append(label);
      inputs.push(input);
      outputs.push(output);
    }
    const change = () => {
      const low = Number(inputs[0].value), high = Number(inputs[1].value);
      outputs[0].value = String(low);
      outputs[1].value = String(high);
      if (high > low) {
        this.colorOverride = [low, high];
        this.setSpec(this.spec);
      }
    };
    inputs.forEach((input) => input.oninput = change);
    const done = document.createElement("button");
    done.textContent = "Done";
    done.onclick = () => {
      editor.remove();
      this.editor = void 0;
    };
    editor.append(done);
    stage.append(editor);
    inputs[1].focus();
  }
  reset() {
    this.viewport.reset();
    this.draw();
  }
  schedule() {
    cancelAnimationFrame(this.pending);
    this.pending = requestAnimationFrame(() => this.draw());
  }
  draw() {
    const style = getComputedStyle(this.root);
    const width = Math.max(this.spec.compact_axes ? 150 : 260, Math.min(1600, this.root.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight)));
    this.canvas.style.width = width + "px";
    this.canvas.style.height = this.height + "px";
    this.rect = Array.from(this.view.render_plot(this.specJSON, width, this.height, Math.min(devicePixelRatio || 1, 2), this.viewport.bounds()));
    this.colorButton.hidden = !this.spec.field && !this.spec.sky;
    Object.assign(this.colorButton.style, { left: this.rect[0] + this.rect[2] + 8 + "px", top: this.rect[1] + "px", width: "28px", height: this.rect[3] + "px" });
    this.canvas.setAttribute("aria-label", `${this.spec.ylabel} versus ${this.spec.xlabel}`);
    this.root.dataset.renderer = "rustplotlib-wasm-series";
    this.root.dataset.viewBounds = JSON.stringify(Array.from(this.viewport.bounds()));
    this.root.dataset.seriesCount = String(this.spec.series.length);
    this.root.dataset.sampleCount = String(this.spec.series.reduce((n, s) => n + s.points.length, 0));
  }
  dispose() {
    this.unbind();
    this.editor?.remove();
    this.observer.disconnect();
    cancelAnimationFrame(this.pending);
    this.view.free();
    this.viewport.free();
    this.root.replaceChildren();
  }
};

// web/health.mjs
function monitorHealth(ops, packet, now = Date.now() / 1e3) {
  const unknown = (label, detail) => ({ label, state: "unknown", detail });
  const opsTime = Date.parse(ops?.generated_utc) / 1e3, opsFresh = Number.isFinite(opsTime) && now - opsTime >= -60 && now - opsTime < 1800;
  let disk = unknown("Disks", "Awaiting a current disk report"), receiver = unknown("Receiver", "Awaiting a current service report"), phase = unknown("Phases", "Awaiting a current watchdog check");
  if (opsFresh) {
    const disks = ops.disks || [], critical = disks.filter((d) => d.critical || d.used_percent >= 95), warning = disks.filter((d) => d.warning || d.used_percent >= 80);
    const worst = [...disks].filter((d) => Number.isFinite(d.used_percent)).sort((a, b) => b.used_percent - a.used_percent)[0];
    disk = { label: "Disks", state: critical.length ? "bad" : disks.some((d) => d.error) || !disks.length ? "unknown" : warning.length ? "warn" : "ok", detail: worst ? `${worst.path.replace("/media/", "")}: ${worst.used_percent.toFixed(1)}% \xB7 ${(worst.free_bytes / 2 ** 30).toFixed(0)} GiB free` : "Disk measurements unavailable" };
    const services = ops.services || [], failed = services.filter((s) => s.active_state !== "active");
    receiver = { label: "Receiver", state: failed.length ? "bad" : services.length ? "ok" : "unknown", detail: failed.length ? failed.map((s) => s.name.replace("pansy-", "").replace(".service", "") + ": " + s.active_state).join(", ") : "Acquisition and processing services active" };
    const p = ops.phase_health;
    if (p && Number.isFinite(p.checked_unix_s) && now - p.checked_unix_s >= -60 && now - p.checked_unix_s < 900 && typeof p.ok === "boolean") phase = { label: "Phases", state: p.ok ? "ok" : "bad", detail: p.reason };
    else if (p) phase = unknown("Phases", p.ok == null ? p.reason : "Last watchdog phase result is over 15 minutes old");
  }
  const source = packet?.generated_unix_s, raw = packet?.freshness?.Raw;
  if (Number.isFinite(source) && now - source < 1800 && now - source >= -60 && Number.isFinite(raw) && source - raw > 600) receiver = { label: "Receiver", state: "bad", detail: `Raw recording stalled: ${Math.round((source - raw) / 60)} min behind at source` };
  else if (receiver.state === "ok" && (!Number.isFinite(source) || now - source >= 1800 || !Number.isFinite(raw))) receiver = unknown("Receiver", "Services active; current raw-recording health unconfirmed");
  const ages = Object.values(packet?.freshness || {}).filter(Number.isFinite).map((t) => Math.max(0, source - t));
  const processing = Number.isFinite(source) && now - source < 1800 && ages.length ? { label: "Processing", state: Math.max(...ages) >= 43200 ? "bad" : "ok", detail: `Largest source lag: ${(Math.max(...ages) / 3600).toFixed(1)} h \xB7 red at 12 h` } : unknown("Processing", "Awaiting current source-stage ages");
  const items = [disk, receiver, phase, processing];
  return { items, state: items.some((s) => s.state === "bad") ? "bad" : items.some((s) => s.state === "unknown") ? "unknown" : items.some((s) => s.state === "warn") ? "warn" : "ok" };
}

// web/monitor_data.mjs?v=restore-2
var colors = ["#0057d9", "#e52521", "#00872f", "#9b19be", "#ef8a00", "#009eaa", "#a44d00", "#202020"];
function chart(series, xlabel, ylabel, { origin, bounds } = {}) {
  const points = series.flatMap((s) => s.points).filter((p) => p.every((v) => v !== null && Number.isFinite(v)));
  if (!points.length && !bounds) throw Error(`No numeric observations for ${ylabel}`);
  if (!bounds) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x, y] of points) {
      x0 = Math.min(x0, x);
      x1 = Math.max(x1, x);
      y0 = Math.min(y0, y);
      y1 = Math.max(y1, y);
    }
    const dx = Math.max((x1 - x0) * 0.025, 1e-5), dy = Math.max((y1 - y0) * 0.1, Math.abs(y1) * 0.01, 1e-5);
    bounds = [x0 - dx, y0 - dy, x1 + dx, y1 + dy];
  }
  return { bounds, xlabel, ylabel, series, ...origin !== void 0 ? { utc_origin_seconds: origin } : {} };
}
function zenithTemperature(model) {
  const d = model.noise_model_data, fits = model.noise_zenith_model_status;
  if (!d?.times_h?.length || !fits || fits.length !== 7) throw Error("Waiting for the zenith-only temperature calibration");
  const series = [];
  fits.forEach((fit, ch) => {
    const gain = fit.power_per_kelvin;
    if (!(gain > 0) || !Number.isFinite(gain) || !Number.isFinite(fit.receiver_temp_k)) return;
    series.push({
      color: colors[ch],
      line: false,
      radius: 1.5,
      points: d.times_h.flatMap((t, i) => {
        if (model.noise_model_origin_unix_s + t * 3600 < model.noise_model_observation_stop_unix_s - 86400) return [];
        const p = d.noise_power[i]?.[0]?.[ch];
        return [[t, p > 0 && Number.isFinite(p) ? p / gain : null]];
      })
    });
  });
  fits.forEach((fit, ch) => {
    if (!(fit.power_per_kelvin > 0) || !Number.isFinite(fit.power_per_kelvin) || !Number.isFinite(fit.receiver_temp_k)) return;
    series.push({
      name: `RX ${ch}`,
      color: colors[ch],
      line: true,
      radius: 0,
      line_width: 2.4,
      points: d.times_h.flatMap((t, i) => {
        if (model.noise_model_origin_unix_s + t * 3600 < model.noise_model_observation_stop_unix_s - 86400) return [];
        const sky = d.sky_temperature_k?.[i]?.[0];
        return [[t, Number.isFinite(sky) && sky >= 0 ? sky + fit.receiver_temp_k : null]];
      })
    });
  });
  return chart(series, "Time (UTC)", "Zenith system noise temperature (K)", { origin: model.noise_model_origin_unix_s });
}
function fitCharts(packet) {
  const fits = packet.fits || [], origin = packet.generated_unix_s - 24 * 3600;
  const bins = new Array(24).fill(0);
  for (const row of fits) {
    const i = Math.floor((row[0] - origin) / 3600);
    if (i >= 0 && i < 24) bins[i]++;
  }
  const counts = chart([{
    color: colors[0],
    name: "Fitted meteors / hour",
    line: true,
    radius: 2,
    points: bins.map((n, i) => [i + 0.5, n])
  }], "Time (UTC)", "Fitted meteors per hour", { origin });
  const speed = chart([{
    color: colors[0],
    line: false,
    radius: 1.4,
    points: fits.map((r) => [(r[0] - origin) / 3600, r[1]])
  }], "Time (UTC)", "Meteor speed (km/s)", { origin, ...!fits.length ? { bounds: [0, 0, 24, 80] } : {} });
  const radiant = {
    ...chart([], "Solar-centered ecliptic longitude (deg)", "Ecliptic latitude (deg)", { bounds: [-180, -90, 180, 90] }),
    sky: { lonlat: fits.filter((r) => Number.isFinite(r[3]) && Number.isFinite(r[4])).map((r) => [r[3], r[4]]), nside: 32, central_longitude: 270, west_positive: true, paper_style: true }
  };
  return { counts, speed, radiant };
}
function detectionHistory(packet) {
  const rows = packet.daily_counts;
  if (!Array.isArray(rows) || !rows.length) throw Error("No historical detection counts available");
  let previous = -Infinity, total = 0;
  const origin = Date.parse(rows[0][0] + "T00:00:00Z") / 1e3;
  const points = [];
  for (const [day, count] of rows) {
    const epoch = Date.parse(day + "T00:00:00Z") / 1e3;
    if (!Number.isFinite(epoch) || epoch <= previous || !Number.isSafeInteger(count) || count < 0) throw Error("Invalid historical detection counts");
    if (epoch - previous > 86400) points.push([(epoch - origin) / 3600, null]);
    points.push([(epoch - origin) / 3600 + 12, count]);
    previous = epoch;
    total += count;
  }
  if (total !== packet.total_detections) throw Error("Historical total does not match daily counts");
  const spec = chart([{ color: "#0f766e", line: true, radius: 1.4, points }], "Date (UTC)", "Meteor detections per day", { origin });
  spec.bounds[1] = 0;
  return { spec, total, first: rows[0][0], last: rows.at(-1)[0], days: rows.length };
}
function phaseChart(packet) {
  const rows = packet.phase || [], origin = packet.generated_unix_s - 86400;
  const spec = chart(
    Array.from({ length: 8 }, (_, ch) => ({
      name: ch === 7 ? "TX ref" : `RX ${ch}`,
      color: colors[ch],
      line: true,
      radius: 2.2,
      line_width: 2.2,
      points: rows.flatMap((row, i) => {
        const p = [(row[0] - origin) / 3600, row[ch + 1] ?? null], previous = rows[i - 1];
        return previous && Math.abs(row[ch + 1] - previous[ch + 1]) > 180 ? [[p[0], null], p] : [p];
      })
    })),
    "Time (UTC)",
    "Relative phase (deg)",
    { origin }
  );
  spec.bounds = [0, spec.bounds[1] - 2, 24, spec.bounds[3] + 2];
  return spec;
}
function rawChart(raw, ch) {
  const channel = raw.channels[ch];
  return { ...chart(
    ["real", "imag"].map((component, i) => ({
      color: colors[i],
      line: true,
      radius: 0,
      points: channel[component].map((v, n) => [n * raw.sample_step_us, v])
    })),
    "Time (\xB5s)",
    ch === 7 ? "TX reference \xB7 ADC" : `RX ${ch} \xB7 ADC`
  ), compact_axes: true, hide_x_labels: ch < 6, panel_label: ch === 7 ? "TX ref \xB7 ADC" : `RX ${ch} \xB7 ADC` };
}
function latencyChart(packet, now = packet.generated_unix_s) {
  const names = ["Raw", "TX", "Matched filter", "Detections", "Cuts", "Modes", "Fits"];
  const labels = ["Raw", "TX", "MF", "Events", "Cuts", "Modes", "Fits"];
  const series = names.flatMap((name, i) => {
    const t = packet.freshness?.[name];
    if (!Number.isFinite(t)) return [];
    const age2 = Math.max(0, now - t) / 60, healthy = age2 < 12 * 60;
    return [{ color: healthy ? "#138a38" : "#d32626", line: false, points: [[i, age2]] }];
  });
  const max = Math.max(1, ...series.map((s) => s.points[0][1] * 1.15));
  return { ...chart(series, "Processing stage", "Latest sample age (min)", { bounds: [-0.6, 0, 6.6, max] }), bars: true, categories: labels };
}
function meteorCharts(m) {
  const series = m.seconds, mean = series.reduce((a, b) => a + b, 0) / series.length, out = {};
  ["east_km", "north_km", "up_km"].forEach((name, i) => {
    const points = series.map((t, j) => [t, m[name][j]]), err = m.residual_std_km?.[i];
    const traces = [{ color: colors[0], line: false, radius: 2.5, points, errors: Number.isFinite(err) ? points.map(() => 2 * err) : [] }];
    if (m.r0_km && m.v0_km_s) traces.push({ color: "#e32626", line: true, radius: 0, points: series.map((t) => [t, m.r0_km[i] + m.v0_km_s[i] * (t - mean)]) });
    const spec = chart(traces, "Time since first echo (s)", ["East (km)", "North (km)", "Up (km)"][i]);
    if (Number.isFinite(err)) {
      spec.bounds[1] -= 2 * err;
      spec.bounds[3] += 2 * err;
    }
    out[["east", "north", "up"][i]] = spec;
  });
  const height = m.up_km.reduce((a, b) => a + b, 0) / m.up_km.length, extent = height * Math.tan(20 * Math.PI / 180) * 1.04;
  const footprints = [[0, 0], [0, 10], [90, 10], [180, 10], [270, 10]].map(([az, za]) => {
    const a = az * Math.PI / 180, z = za * Math.PI / 180, b = 10 * Math.PI / 180;
    const d = [Math.sin(z) * Math.sin(a), Math.sin(z) * Math.cos(a), Math.cos(z)], e = [Math.cos(a), -Math.sin(a), 0], q = [Math.cos(z) * Math.sin(a), Math.cos(z) * Math.cos(a), -Math.sin(z)];
    return { color: "#8b969f", line: true, radius: 0, line_width: 0.6, fill: "#00000013", points: Array.from({ length: 97 }, (_, i) => {
      const p = i * 2 * Math.PI / 96, u = d.map((v, j) => Math.cos(b) * v + Math.sin(b) * (Math.cos(p) * e[j] + Math.sin(p) * q[j]));
      return [height * u[0] / u[2], height * u[1] / u[2]];
    }) };
  });
  out.ground = { ...chart([...footprints, { color: colors[0], line: false, radius: 2.5, points: series.map((t, i) => [m.east_km[i], m.north_km[i]]) }], "East (km)", "North (km)", { bounds: [-extent, -extent, extent, extent] }), equal_aspect: true };
  out.signal = chart([{ color: colors[0], line: false, radius: 2, points: series.map((t, i) => [t, m.snr_db[i]]) }], "Time since first echo (s)", "SNR (dB)");
  if (m.doppler_km_s) out.doppler = chart([{ color: "#148d28", line: false, radius: 3, points: series.map((t, i) => [t, m.doppler_km_s[i]]) }], "Time since first echo (s)", "Measured Doppler (km/s)");
  else if (m.match_function) out.doppler = chart([{ color: "#148d28", line: false, radius: 3, points: series.map((t, i) => [t, m.match_function[i]]) }], "Time since first echo (s)", "Match function");
  if (m.detection_trace) {
    const d = m.detection_trace;
    out.signal = chart([{ color: colors[0], line: false, radius: 2.5, points: d.seconds.map((t, i) => [t, d.range_km[i]]) }], "Event time (s)", "Detected range (km)");
    if (!m.doppler_km_s) out.doppler = chart([{ color: "#148d28", line: false, radius: 2.5, points: d.seconds.map((t, i) => [t, d.doppler_km_s[i]]) }], "Event time (s)", "Measured Doppler (km/s)");
  }
  if (m.range_time) {
    const r = m.range_time;
    out.signal = { ...chart([], "Time since first echo (s)", "Range (km)", { bounds: [Math.min(...r.seconds), Math.min(...r.range_km), Math.max(...r.seconds), Math.max(...r.range_km)] }), field: { x: axisEdges(r.seconds), y: axisEdges(r.range_km), values: r.snr_db.flat(), limits: [0, 20], label: "SNR (dB)", palette: "turbo" } };
  }
  return out;
}
var axisEdges = (values) => [values[0] - (values[1] - values[0]) / 2, ...values.slice(1).map((v, i) => (v + values[i]) / 2), values.at(-1) + (values.at(-1) - values.at(-2)) / 2];
function rtiChart(manifest2) {
  if (manifest2.schema === "pansy_zenith_display_v1") {
    const nx = manifest2.x.length - 1, values = new Array(nx * (manifest2.y.length - 1)).fill(null);
    for (const [c, r, v] of manifest2.cells) values[r * nx + c] = v;
    return { ...chart([], "Time (UTC)", "Zenith altitude (km)", { origin: manifest2.axis_start_us / 1e6, bounds: [0, 50, 24, 120] }), field: { x: manifest2.x, y: manifest2.y, values, limits: [0, 13], palette: "plasma", label: "SNR (dB)", missing_value: 0 } };
  }
  const data = rtiData(manifest2)[0];
  return { ...chart([], "Time (UTC)", "Zenith altitude (km)", { origin: manifest2.axis_start_us / 1e6, bounds: [0, 50, 24, 120] }), field: { x: Array.from(data.x), y: Array.from(data.y), values: Array.from(data.z, (v) => Number.isFinite(v) ? v : null), limits: [0, 13], palette: "plasma", label: "SNR (dB)", missing_value: 0 } };
}
function rtiData(manifest2) {
  const frames = [...manifest2.frame_packets || []].sort((a, b) => a.start_us - b.start_us);
  const geom = manifest2.geometry, first = manifest2.axis_start_us, nr = geom.slant_range_km.length;
  if (!frames.length) throw Error("No PMSE mode summaries have arrived for this UTC day");
  const columns = [], edges = [];
  for (const f of frames) {
    const left = Math.max(first, f.start_us), right = Math.min(manifest2.axis_stop_us, f.stop_us);
    if (right <= left) continue;
    if (edges.length && left < edges.at(-1)) throw Error("Overlapping PMSE intervals");
    if (edges.length && left > edges.at(-1)) {
      columns.push(null);
      edges.push(left);
    }
    if (!edges.length) edges.push(left);
    columns.push(f);
    edges.push(right);
  }
  const x = Float32Array.from(edges, (t) => (t - first) / 36e8), nx = columns.length;
  const axisEdges2 = (values) => Float32Array.from([
    values[0] - (values[1] - values[0]) / 2,
    ...values.slice(1).map((v, i) => (v + values[i]) / 2),
    values.at(-1) + (values.at(-1) - values.at(-2)) / 2
  ]);
  return Array.from({ length: 5 }, (_, beam) => {
    const z = new Float32Array(nx * nr).fill(NaN);
    columns.forEach((f, c) => {
      if (!f) return;
      f.index.forEach(([b, bin2, r], i) => {
        if (b !== beam || r < 0 || r >= nr || !Number.isFinite(f.snr_db[i])) return;
        const cell = r * nx + c;
        z[cell] = Number.isNaN(z[cell]) ? f.snr_db[i] : Math.max(z[cell], f.snr_db[i]);
      });
    });
    return { x, y: axisEdges2(geom.altitude_km[beam]), z };
  });
}
function bin(edges, value) {
  if (!(value >= edges[0] && value < edges.at(-1))) return -1;
  let lo = 0, hi = edges.length - 1;
  while (hi - lo > 1) {
    const mid = lo + hi >> 1;
    if (edges[mid] <= value) lo = mid;
    else hi = mid;
  }
  return lo;
}
function detectionField(d, selected) {
  const nx = d.x.length - 1, nr = d.y.length - 1, values = new Array(nx * nr).fill(null);
  const peaks = /* @__PURE__ */ new Map(), saved = /* @__PURE__ */ new Map(), groups = [];
  for (const b of d.beams) {
    if (selected !== "all" && String(b.beam) !== selected) continue;
    const beam = /* @__PURE__ */ new Map();
    peaks.set(b.beam, beam);
    for (let c = 0; c < nx; c++) if (b.coverage[c]) {
      for (let r = 0; r < nr; r++) values[r * nx + c] = d.display_floor_db;
    }
    for (const [c, r, v] of b.cells) {
      const i = r * nx + c;
      values[i] = Math.max(values[i] ?? d.display_floor_db, v);
      beam.set(i, v);
    }
  }
  for (const [index, track] of d.published_tracks.entries()) {
    const id = index + 1, indices = /* @__PURE__ */ new Set();
    for (const [time, range, beam] of track) {
      const c = bin(d.x, time), r = bin(d.y, range);
      if (c < 0 || r < 0) continue;
      const i = r * nx + c, v = peaks.get(beam)?.get(i);
      if (v === void 0) continue;
      if (!saved.has(i)) saved.set(i, /* @__PURE__ */ new Map());
      const members = saved.get(i);
      members.set(id, Math.max(members.get(id) ?? -Infinity, v));
      indices.add(i);
    }
    if (indices.size) groups.push({ id, size: indices.size });
  }
  const cells = Array.from(saved, ([i, members]) => [i % nx, Math.floor(i / nx), Array.from(members)]);
  return { values, cells, groups };
}
var groupColors = ["#005bff", "#e33a00", "#00865a", "#8c20e0", "#c17b00", "#0088b0", "#c8004d", "#526d00"];
var groupColor = (id) => groupColors[id - 1] ?? "hsl(" + (id * 137.508 % 360).toFixed(2) + " 96% 38%)";
var overlapColor = "#ff00de";
function groupBounds({ x, y }, cells, id) {
  let left = Infinity, right = -Infinity, bottom = Infinity, top = -Infinity;
  for (const [c, r, members] of cells) {
    if (!members.some(([n]) => n === id)) continue;
    left = Math.min(left, x[c]);
    right = Math.max(right, x[c + 1]);
    bottom = Math.min(bottom, y[r]);
    top = Math.max(top, y[r + 1]);
  }
  if (!Number.isFinite(left)) return null;
  function interval(edges, lo, hi, min) {
    const span = edges.at(-1) - edges[0], mid = ((lo + hi) / 2 - edges[0]) / span;
    const width = Math.min(1, Math.max(min, 2 * (hi - lo), 10 * (edges[1] - edges[0])) / span);
    const start = Math.max(0, Math.min(1 - width, mid - width / 2));
    return [start, start + width];
  }
  const [x0, x1] = interval(x, left, right, 2 / 3600), [y0, y1] = interval(y, bottom, top, 8);
  return [x0, y0, x1, y1];
}
var detectionScale = [[5, [0, 191, 216]], [15, [0, 91, 255]], [25, [157, 0, 209]], [35, [224, 0, 45]], [40, [255, 101, 0]]];
function detectionColor(db) {
  for (let i = 1; i < detectionScale.length; i++) {
    const [a, left] = detectionScale[i - 1], [b, right] = detectionScale[i];
    if (db <= b || i === detectionScale.length - 1) {
      const t = Math.max(0, Math.min(1, (db - a) / (b - a)));
      return "rgb(" + left.map((v, j) => Math.round(v + (right[j] - v) * t)).join(",") + ")";
    }
  }
}

// web/monitor.js
var $ = (id) => document.getElementById(id);
var plots = /* @__PURE__ */ new Map();
var pending = /* @__PURE__ */ new Map();
var telemetry;
var operations;
var rti;
var chosenDay = "";
var manifest;
var followLive = true;
var cardControls = /* @__PURE__ */ new Map();
var plotHeight = (id) => id.startsWith("raw-") ? Number(id.slice(4)) < 6 ? 105 : 132 : id === "meteorPositions" ? 550 : id === "detectionOriginal" ? 440 : id === "meteorGround" ? 280 : id.startsWith("meteor") ? 220 : ["rti", "processing"].includes(id) ? 255 : id === "speed" ? 275 : 300;
var rtiRetry;
var checkingTelemetry = false;
var telemetryError = "";
var utc = (t) => new Date(t * 1e3).toISOString().replace("T", " ").slice(0, 19) + " UTC";
function message(id, text) {
  $(id).textContent = text;
}
function freshness() {
  if (!telemetry || !Number.isFinite(telemetry.generated_unix_s)) return;
  const mf = telemetry.freshness?.["Matched filter"];
  const age2 = Date.now() / 1e3 - telemetry.generated_unix_s, raw = telemetry.freshness?.Raw, rawAge = Date.now() / 1e3 - raw;
  message("freshness", `Source telemetry ${utc(telemetry.generated_unix_s)} \xB7 raw voltage ${Number.isFinite(rawAge) ? Math.max(0, rawAge).toFixed(0) + " s old" : "unavailable"}${Number.isFinite(mf) ? " \xB7 matched filter through " + utc(mf) : ""}${age2 > 1800 ? " \xB7 telemetry delayed" : ""}${checkingTelemetry ? " \xB7 checking for updates\u2026" : ""}${telemetryError ? " \xB7 " + telemetryError : ""}`);
  $("freshness").classList.toggle("stale", !!telemetryError || age2 > 1800 || !Number.isFinite(raw) || rawAge > 600);
}
function snapshot(name) {
  try {
    return JSON.parse(sessionStorage.getItem("pansy-monitor-v2:" + name) || "null");
  } catch {
    return null;
  }
}
function saveSnapshot(name, data) {
  try {
    sessionStorage.setItem("pansy-monitor-v2:" + name, JSON.stringify(data));
  } catch {
  }
}
async function json(url) {
  const controller = new AbortController(), timer = setTimeout(() => controller.abort(), 3e4);
  try {
    const response = await fetch(url, { cache: "no-cache", signal: controller.signal });
    if (!response.ok) throw Object.assign(Error(`HTTP ${response.status}`), { status: response.status });
    return await response.json();
  } finally {
    clearTimeout(timer);
  }
}
async function draw(id, spec) {
  const height = plotHeight(id), controls = cardControls.get($(id).closest(".card"));
  if (!plots.has(id)) {
    if (!pending.has(id)) pending.set(id, InteractiveSeriesPlot.mount($(id), spec, { height, controls }).then((p) => {
      if (id === "detectionOriginal") attachSavedCells(p);
      plots.set(id, p);
      return p;
    }).finally(() => pending.delete(id)));
    await pending.get(id);
  }
  plots.get(id).setSpec(spec);
}
async function attempt(id, fn) {
  try {
    await fn();
    $(id).classList.remove("error");
  } catch (error) {
    if (!plots.has(id) && !$(id).querySelector("canvas")) message(id, `Awaiting data: ${error.message}`);
    console.warn(id, error);
  }
}
function table(root, headers, rows) {
  const t = document.createElement("table"), head = document.createElement("tr");
  headers.forEach((s) => {
    const th = document.createElement("th");
    th.textContent = s;
    head.append(th);
  });
  t.append(head);
  for (const row of rows) {
    const tr = document.createElement("tr");
    row.forEach((s) => {
      const td = document.createElement("td");
      td.textContent = s;
      tr.append(td);
    });
    t.append(tr);
  }
  root.replaceChildren(t);
}
async function refreshNoise() {
  try {
    message("noiseStatus", "Loading receiver temperatures\u2026");
    let model;
    try {
      model = await json("/rvd/data/monitor-noise.json");
      if (!model.noise_model_data?.sky_temperature_k) model = await json("/rvd/data/sky-noise/status.json");
    } catch (error) {
      if (error.status !== 404) throw error;
      model = await json("/rvd/data/sky-noise/status.json");
    }
    await draw("noiseTemperature", zenithTemperature(model));
    const fits = model.noise_zenith_model_status;
    table($("noiseFits"), ["Receiver", "Zenith fitted Trec (K)", "Fit RMS", "Calibration status"], fits.map((f, ch) => [
      `RX ${ch}`,
      Number.isFinite(f.receiver_temp_k) ? f.receiver_temp_k.toFixed(0) : "Unavailable",
      Number.isFinite(f.fractional_rms) ? (100 * f.fractional_rms).toFixed(1) + "%" : "\u2014",
      f.status
    ]));
    const age2 = Date.now() / 1e3 - model.noise_model_observation_stop_unix_s;
    message("noiseStatus", `Zenith only \xB7 measured system temperature, not receiver offset \xB7 observations through ${utc(model.noise_model_observation_stop_unix_s)}${age2 > 3600 ? " \xB7 source data delayed" : ""}`);
  } catch (error) {
    message("noiseStatus", `Temperature refresh delayed: ${error.message}. Last successful plot is retained.`);
  }
}
async function refreshRTI() {
  try {
    if (!rti) {
      const cached = snapshot("overview");
      if (cached) {
        try {
          await draw("rti", rtiChart(cached));
          rti = plots.get("rti");
          message("pmseStatus", `${cached.selected_day} \xB7 source spectra through ${utc(cached.latest_mode_us / 1e6)} \xB7 checking for updates\u2026`);
        } catch {
        }
      }
    }
    let latest;
    try {
      latest = await json("/rvd/data/monitor-overview.json");
    } catch {
      latest = await json("/rvd/data/manifest.json");
    }
    const days = latest.available_days || [];
    if (followLive || !chosenDay || !days.includes(chosenDay)) chosenDay = days.at(-1) || latest.selected_day;
    $("day").replaceChildren(...days.map((day) => {
      const option = document.createElement("option");
      option.value = day;
      option.textContent = day;
      return option;
    }));
    $("day").value = chosenDay;
    const data = latest.selected_day === chosenDay ? latest : await json(`/rvd/data/days/${chosenDay}.json`);
    if (!(data.frame_count || data.frame_packets?.length)) throw Error("No completed mesosphere modes available");
    manifest = data;
    if (data.schema === "pansy_zenith_display_v1") saveSnapshot("overview", data);
    await draw("rti", rtiChart(data));
    rti = plots.get("rti");
    clearTimeout(rtiRetry);
    message("pmseStatus", `${chosenDay} \xB7 ${data.frame_count ?? data.frame_packets.length} completed modes \xB7 source spectra through ${utc(data.latest_mode_us / 1e6)}`);
  } catch (error) {
    message("pmseStatus", `PMSE refresh delayed: ${error.message}. Last successful plot is retained.`);
    if (!rti) {
      clearTimeout(rtiRetry);
      rtiRetry = setTimeout(() => void refreshRTI(), 1e4);
    }
  }
}
function renderRaw() {
  if (!telemetry?.raw) return;
  return Promise.all(telemetry.raw.channels.map((_, ch) => attempt(`raw-${ch}`, () => draw(`raw-${ch}`, rawChart(telemetry.raw, ch)))));
}
async function renderTelemetry(data, checking = false) {
  telemetry = data;
  checkingTelemetry = checking;
  freshness();
  renderHealth();
  const fits = fitCharts(data);
  for (const [id, select] of [["counts", "counts"], ["speed", "speed"], ["radiant", "radiant"]]) await attempt(id, () => draw(id, fits[select]));
  await attempt("phase", () => draw("phase", phaseChart(data)));
  if (data.meteor) {
    const m = data.meteor;
    message("meteorStatus", utc(m.time_unix_s));
    const views = meteorCharts(m), ids = { east: "meteorEast", north: "meteorNorth", up: "meteorUp", ground: "meteorGround", signal: "meteorSignal", doppler: "meteorDoppler" };
    for (const [key2, spec] of Object.entries(views)) await attempt(ids[key2], () => draw(ids[key2], spec));
    const speed = m.v0_km_s ? Math.hypot(...m.v0_km_s).toFixed(1) + " km/s \xB7 " : "";
    message("meteorDetail", speed + (m.residual_std_km ? "Blue: measured points, error bars \xB12 residual RMS \xB7 red: saved straight-line fit. " : "") + (m.range_time ? "" : m.detection_trace ? "Range and Doppler show saved upstream detected peaks; the full range\u2013time field appears after the next fitted event." : "This legacy fit lacks range\u2013time and measured-Doppler arrays; showing the available SNR and match-function diagnostics."));
  }
  if (data.raw) {
    message("rawStatus", `${utc(data.raw.start_unix_s)} \xB7 ${data.raw.units}`);
    await renderRaw();
  } else message("rawStatus", `Raw trace unavailable: ${data.errors?.raw || "no sample yet"}`);
  await attempt("processing", () => draw("processing", latencyChart(data)));
  if (!document.body.dataset.primaryReadyMs) document.body.dataset.primaryReadyMs = String(Math.round(performance.now()));
}
async function refreshTelemetry() {
  checkingTelemetry = true;
  freshness();
  const incoming = json("./monitor-data.json").then((data) => ({ data })).catch((error) => ({ error }));
  try {
    if (!telemetry) {
      const cached = snapshot("telemetry");
      if (cached) {
        try {
          await renderTelemetry(cached, true);
        } catch {
        }
      }
    }
    const { data, error } = await incoming;
    if (error) throw error;
    telemetryError = "";
    await renderTelemetry(data);
    saveSnapshot("telemetry", data);
  } catch (error) {
    telemetryError = `Refresh delayed: ${error.message}`;
    checkingTelemetry = false;
    if (telemetry) freshness();
    else message("freshness", `Telemetry refresh delayed: ${error.message}.`);
    $("freshness").classList.add("stale");
  }
}
async function refreshOperations() {
  try {
    const ops = await json("./ops_status.json");
    operations = ops;
    renderHealth();
    message("operationsStatus", `Source service report ${ops.generated_utc}`);
    const services = ops.services.map((s) => {
      const node = document.createElement("span");
      node.className = "service" + (s.active_state === "active" ? "" : " bad");
      node.textContent = s.name.replace("pansy-", "").replace(".service", "") + ": " + s.active_state;
      return node;
    });
    $("serviceStatus").replaceChildren(...services);
    const inactive = ops.services.filter((s) => s.active_state !== "active").length;
    message("healthSummary", inactive ? `${inactive} services not active` : "all services active");
    $("healthSummary").className = inactive ? "bad" : "ok";
    table($("diskStatus"), ["Disk", "Used", "Free (GiB)", "Health"], ops.disks.map((d) => [d.path, d.used_percent?.toFixed(1) + "%", d.free_bytes == null ? "Unavailable" : (d.free_bytes / 2 ** 30).toFixed(1), d.error ? "Unknown" : d.critical ? "CRITICAL \u226595%" : d.warning ? "Warning \u226580%" : "OK"]));
  } catch (error) {
    message("operationsStatus", `Operations refresh delayed: ${error.message}`);
  }
}
var lastBackup = snapshot("backup");
var priorBackup;
var stamp = (iso) => Number.isFinite(Date.parse(iso)) ? utc(Date.parse(iso) / 1e3) : "Unavailable";
function renderBackup(backup) {
  const channels = backup.channels || [], summary = transferSummary(backup, priorBackup);
  message("transferSummary", summary.text);
  $("transferSummary").parentElement.classList.toggle("warning", summary.warning);
  $("transferChannels").replaceChildren(...channels.map((c) => {
    const item = document.createElement("div"), label = document.createElement("strong"), status = document.createElement("span");
    label.textContent = { simple_meteor_fit: "Fits", cut: "Cutouts", tx: "TX" }[c.channel] || c.channel;
    status.textContent = age(c.newest_entry_utc) + " old";
    item.title = stamp(c.newest_entry_utc) + " \xB7 " + transferState(c);
    item.className = Number(c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code) > 0 ? "failed" : "";
    item.append(label, status);
    return item;
  }));
  const description = document.createElement("p");
  description.textContent = "Latest metadata records on Revontuli \xB7 report " + stamp(backup.generated_utc) + ". Record times refer to observations. A running process alone does not confirm delivery.";
  const remote = document.createElement("div"), mirror = document.createElement("div");
  remote.className = mirror.className = "table-wrap";
  $("backupStatus").replaceChildren(description, remote, mirror);
  table(remote, ["Channel", "Newest on Revontuli", "Data age", "Last attempt ended", "Result / current activity"], channels.map((c) => [c.channel, stamp(c.newest_entry_utc), age(c.newest_entry_utc), stamp(c.last_rsync_finished), transferState(c)]));
  table(mirror, ["Channel", "Newest on URDR", "Data age"], (backup.local_mirror?.channels || []).map((c) => [c.channel, stamp(c.mirror_newest_entry_utc), age(c.mirror_newest_entry_utc)]));
}
async function refreshBackup() {
  try {
    const backup = await json("./status.json");
    if (lastBackup?.generated_utc !== backup.generated_utc) priorBackup = lastBackup;
    lastBackup = backup;
    saveSnapshot("backup", backup);
    renderBackup(backup);
  } catch (error) {
    if (lastBackup) renderBackup(lastBackup);
    $("transferSummary").parentElement.classList.add("warning");
    message("transferSummary", "Transfer report unavailable \xB7 " + error.message + (lastBackup ? " \xB7 showing last report from " + stamp(lastBackup.generated_utc) : ""));
  }
}
async function refreshHistory() {
  try {
    const packet = await json("./detections_daily.json"), history = detectionHistory(packet);
    await draw("detectionHistory", history.spec);
    message("historyStatus", `${history.total.toLocaleString("en-US")} total meteor detections \xB7 ${history.first}\u2013${history.last} UTC \xB7 ${history.days} reported days \xB7 updated ${packet.generated_utc.replace("T", " ").replace(/\.\d+\+00:00$/, " UTC")}`);
  } catch (error) {
    message("historyStatus", `Historical counts refresh delayed: ${error.message}. Last successful plot is retained.`);
  }
}
for (let ch = 0; ch < 8; ch++) {
  const root = document.createElement("div");
  root.id = `raw-${ch}`;
  root.className = "plot";
  $("rawVoltage").append(root);
}
var lastHealth = "";
function renderHealth() {
  const health = monitorHealth(operations, telemetry);
  const key2 = JSON.stringify(health);
  if (key2 === lastHealth) return;
  lastHealth = key2;
  $("systemHealth").dataset.state = health.state;
  message("overallHealth", { ok: "RECEIVER OK", bad: "ACTION REQUIRED", warn: "CHECK DISK HEADROOM", unknown: "HEALTH NOT FULLY CONFIRMED" }[health.state]);
  $("healthItems").replaceChildren(...health.items.map((item) => {
    const node = document.createElement("div");
    node.className = "health-item";
    node.dataset.state = item.state;
    const label = document.createElement("strong"), detail = document.createElement("span");
    label.textContent = `${item.label}: ${item.state === "bad" ? "FAULT" : item.state === "warn" ? "WARNING" : item.state === "unknown" ? "UNKNOWN" : "OK"}`;
    detail.textContent = item.detail;
    node.append(label, detail);
    return node;
  }));
}
var maximized;
function restoreCard() {
  if (!maximized) return;
  const { card, button, scroll, title } = maximized;
  card.classList.remove("maximized");
  button.textContent = "Maximize";
  button.setAttribute("aria-label", `Maximize ${title}`);
  button.setAttribute("aria-expanded", "false");
  document.body.classList.remove("has-maximized");
  for (const [id, p] of plots) if (card.contains($(id))) p.setHeight(plotHeight(id));
  maximized = void 0;
  window.scrollTo(0, scroll);
  button.focus({ preventScroll: true });
}
for (const card of document.querySelectorAll("section.card")) {
  const top = document.createElement("div");
  top.className = "card-top";
  const heading = card.querySelector(":scope > .heading,:scope > h2"), title = card.querySelector("h2")?.textContent || "panel";
  if (heading) top.append(heading);
  const actions = document.createElement("div");
  actions.className = "card-actions";
  if (card.querySelector(".plot,.raw-grid")) {
    const controls = new PlotControlGroup();
    cardControls.set(card, controls);
    actions.append(controls.element);
  }
  const button = document.createElement("button");
  button.type = "button";
  button.className = "maximize";
  button.textContent = "Maximize";
  button.setAttribute("aria-expanded", "false");
  button.setAttribute("aria-label", `Maximize ${title}`);
  button.onclick = () => {
    if (maximized?.card === card) {
      restoreCard();
      return;
    }
    restoreCard();
    maximized = { card, button, scroll: window.scrollY, title };
    card.classList.add("maximized");
    document.body.classList.add("has-maximized");
    button.textContent = "Restore";
    button.setAttribute("aria-label", `Restore ${title}`);
    button.setAttribute("aria-expanded", "true");
    for (const [id, p] of plots) if (card.contains($(id))) p.setHeight(id.startsWith("raw-") ? Math.max(plotHeight(id), Math.floor((innerHeight - 200) / 4)) : Math.max(plotHeight(id), Math.min(650, innerHeight - 220)));
    card.scrollTop = 0;
    button.focus({ preventScroll: true });
  };
  actions.append(button);
  top.append(actions);
  card.prepend(top);
}
document.addEventListener("keydown", (event) => {
  if (event.key === "Escape") restoreCard();
});
$("day").onchange = () => {
  chosenDay = $("day").value;
  followLive = chosenDay === $("day").options[$("day").options.length - 1]?.value;
  void refreshRTI();
};
function clock() {
  message("utc", utc(Date.now() / 1e3));
  freshness();
  renderHealth();
}
clock();
setInterval(clock, 1e3);
var refreshing = false;
async function refresh() {
  if (refreshing) return;
  refreshing = true;
  $("refresh").disabled = true;
  try {
    await Promise.allSettled([refreshRTI(), refreshNoise(), refreshTelemetry(), refreshOperations(), refreshBackup(), refreshHistory(), refreshDetectionDiagnostics(), refreshDetectionOverview(), refreshMeteorPositions()]);
  } finally {
    refreshing = false;
    $("refresh").disabled = false;
    if (!document.body.dataset.initialReadyMs) document.body.dataset.initialReadyMs = String(Math.round(performance.now()));
  }
}
$("refresh").onclick = () => void refresh();
var detectionIndex;
var detectionPacket;
var detectionSelected = "";
var followLatestEcho = true;
var decisions = ["Unresolved", "Stationary-compatible", "Phase-inconsistent", "Radial head candidate", "Angular head candidate"];
async function refreshDetectionDiagnostics() {
  try {
    detectionIndex = await json("detection/index.json");
    const frames = newestFirst(detectionIndex.frames || []);
    if (!frames.length) throw Error("No completed diagnostic samples have arrived");
    if (followLatestEcho || !frames.some((f) => f.file === detectionSelected)) detectionSelected = frames[0].file;
    $("detectionFrame").replaceChildren(...frames.map((f) => {
      const o = document.createElement("option");
      o.value = f.file;
      o.textContent = utc(f.epoch_unix_s) + (f.recovered_event ? " \xB7 supplemental example" : "");
      o.selected = f.file === detectionSelected;
      return o;
    }));
    if (isEchoView()) await loadDetectionFrame();
  } catch (error) {
    message("detectionStatus", `Detection diagnostics delayed: ${error.message}`);
  }
}
async function loadDetectionFrame() {
  if (!/^frame-[0-9]+\.json$/.test(detectionSelected)) throw Error("Invalid diagnostic frame");
  const previous = detectionPacket?.epoch_unix_s;
  const file = detectionSelected;
  const packet = await json("detection/" + file);
  if (file !== detectionSelected || !isEchoView()) return;
  detectionPacket = packet;
  showDownload(file);
  if (detectionPacket.epoch_unix_s !== previous) {
    const head = detectionPacket.proposals.find((p) => p.published_match === true && p.decision === 3);
    if (head?.points.length) {
      const counts = [0, 0, 0, 0, 0];
      for (const p of head.points) counts[p[2]]++;
      $("detectionBeam").value = String(counts.indexOf(Math.max(...counts)));
    }
  }
  await drawDetectionFrame();
}
async function drawDetectionFrame() {
  const d = detectionPacket;
  if (!d || !isEchoView()) return;
  const beam = Number($("detectionBeam").value), b = d.beams.find((b2) => b2.beam === beam), nx = d.x.length - 1, nr = d.y.length - 1;
  const xlabel = `Seconds from ${utc(d.epoch_unix_s).slice(11, 19)} UTC`;
  const shown = d.proposals.filter((p) => p.points.some((p2) => p2[2] === beam));
  const layer = $("detectionLayer").value;
  const series = [];
  function overlay(name, color, radius, tracks) {
    const points = tracks.flatMap((track) => track.filter((p) => p[2] === beam).map((p) => [p[0], p[1]]));
    if (points.length) series.push({ name, color, line: false, radius, points });
  }
  if (layer === "all") overlay("Other supplemental proposals", "#87339e", 2, shown.filter((p) => p.decision < 3).map((p) => p.points));
  if (layer !== "saved") overlay("Supplemental head candidates", "#d45100", 3, shown.filter((p) => p.decision >= 3).map((p) => p.points));
  overlay("Saved detections", "#006bd6", layer === "saved" ? 2.3 : 1.5, d.published_tracks || []);
  const values = new Array(nx * nr).fill(null);
  if (b.pixels_hex && b.pixels_hex.length !== nx * nr * 4) throw Error("Invalid echo image dimensions");
  b.coverage.forEach((count, col) => {
    if (!count) return;
    for (let row = 0; row < nr; row++) {
      const i = row * nx + col;
      values[i] = b.pixels_hex ? parseInt(b.pixels_hex.slice(i * 4, i * 4 + 2), 16) * b.pixel_unit_db : d.display_floor_db;
    }
  });
  if (!b.pixels_hex) for (const [col, row, value] of b.cells) values[row * nx + col] = value;
  await draw("detectionOriginal", {
    bounds: [d.x[0], Math.max(60, d.y[0]), d.x.at(-1), Math.min(140, d.y.at(-1))],
    xlabel,
    ylabel: "Slant range (km)",
    series,
    field: { x: d.x, y: d.y, values, limits: d.background_limits_db, palette: "gray_r", missing_color: "#e1e9ef", label: "Power above background (dB)" }
  });
  const saved = (d.published_tracks || []).filter((track) => track.some((p) => p[2] === beam)).length;
  const age2 = Date.now() / 1e3 - d.epoch_unix_s;
  const enabled = detectionIndex.health?.supplement_enabled;
  const mode = typeof enabled === "boolean" ? `The live feed reports the supplement ${enabled ? "enabled" : "disabled"}.` : "Production detector status unavailable.";
  message("detectionMode", age2 > 900 ? "Production detector status is delayed." : mode);
  const state = !b.coverage.some(Boolean) ? "No sampled pulses in this beam" : saved ? `${saved} saved detection trace${saved === 1 ? "" : "s"} in this beam` : "No saved detection in this beam";
  message("detectionStatus", `${utc(d.epoch_unix_s)} \xB7 ${state}${followLatestEcho && age2 > 900 ? " \xB7 Latest sample delayed" : ""}`);
  const status = (match, complete) => match === true ? "Saved" : match === false ? complete ? "No match" : "Pending" : "Not checked";
  table($("detectionDecisions"), ["Proposal", "Selector decision", "Pulses", "Peak SNR (dB)", "Radial velocity (km/s)", "Moving / stationary range error (km)", "Phase prediction", "Detection match", "Voltage cut", "Saved fit overlap"], shown.map((p) => [String(p.id), decisions[p.decision], String(p.points.length), p.peak_excess_db?.toFixed(1) ?? "\u2014", p.radial_km_s?.toFixed(1) ?? "\u2014", `${p.range_error_km?.toFixed(3) ?? "\u2014"} / ${p.stationary_range_error_km?.toFixed(3) ?? "\u2014"}`, p.phase_prediction?.toFixed(3) ?? "\u2014", status(p.published_match, d.grouping_completed), status(p.cut_match, d.cutting_completed), p.fit_match === false && d.fitting_completed && p.passes_fit_peak_gate === false ? "Below 13.01 dB precheck" : status(p.fit_match, d.fitting_completed)]));
}
$("detectionFrame").onchange = () => {
  detectionSelected = $("detectionFrame").value;
  followLatestEcho = detectionSelected === newestFirst(detectionIndex.frames)[0]?.file;
  void loadDetectionFrame().catch((e) => message("detectionStatus", e.message));
};
for (const id of ["detectionBeam", "detectionLayer"]) {
  $(id).onchange = () => void drawDetectionFrame().catch((e) => message("detectionStatus", e.message));
}
var isEchoView = () => $("detectionView").value === "echo";
function attachSavedCells(plot) {
  const drawBase = plot.draw.bind(plot);
  plot.draw = () => {
    drawBase();
    paintSavedCells(plot);
  };
  plot.canvas.addEventListener("pointermove", (event) => {
    const rect = plot.canvas.getBoundingClientRect();
    const x = (event.clientX - rect.left) * plot.canvas.width / rect.width;
    const y = (event.clientY - rect.top) * plot.canvas.height / rect.height;
    const hits = plot.groupHits.filter(([l, t, w, h]) => x >= l && x < l + w && y >= t && y < t + h);
    plot.canvas.title = hits.map((hit) => hit[4].map(([id, v]) => "Group #" + id + " \xB7 " + v.toFixed(1) + " dB").join(" / ")).join(" \xB7 ");
  });
  paintSavedCells(plot);
}
function paintSavedCells(plot) {
  plot.groupHits = [];
  plot.canvas.title = "";
  const { savedCells, field } = plot.spec;
  if (!savedCells?.length) return;
  const [x0, y0, x1, y1] = plot.viewport.bounds();
  const [left, top, width, height] = plot.rect;
  const { x, y } = field, ctx = plot.canvas.getContext("2d");
  const ratio = Math.min(devicePixelRatio || 1, 2);
  const px = (i) => Math.round(ratio * (left + width * ((x[i] - x[0]) / (x.at(-1) - x[0]) - x0) / (x1 - x0)));
  const py = (i) => Math.round(ratio * (top + height * (y1 - (y[i] - y[0]) / (y.at(-1) - y[0])) / (y1 - y0)));
  ctx.save();
  ctx.resetTransform();
  ctx.beginPath();
  ctx.rect(left * ratio, top * ratio, width * ratio, height * ratio);
  ctx.clip();
  const { focus, isolated, byGroup } = plot.spec;
  for (const [c, r, members] of savedCells) {
    const active = focus && members.find(([id]) => id === focus);
    if (isolated && !active) continue;
    const l = px(c), t = py(r + 1);
    const db = isolated ? active[1] : Math.max(...members.map(([, v]) => v));
    ctx.fillStyle = byGroup ? members.length > 1 ? overlapColor : groupColor(members[0][0]) : detectionColor(db);
    const w = Math.max(1, px(c + 1) - l), h = Math.max(1, py(r) - t);
    ctx.fillRect(l, t, w, h);
    plot.groupHits.push([l, t, w, h, members]);
  }
  ctx.restore();
}
var modeCaption = $("detectionCaption").textContent;
var key = $("detectionKey");
var picker = $("meteorGroup");
var isolate = $("isolateGroup");
function updateGroupKey(groups, focus, byGroup) {
  key.replaceChildren();
  function swatch(color, label) {
    const item = document.createElement("span"), chip = document.createElement("i");
    item.style.whiteSpace = "nowrap";
    chip.style.cssText = "display:inline-block;width:1em;height:.8em;margin:0 .3em 0 .8em;background:" + color;
    item.append(chip, label);
    key.append(item);
  }
  if (byGroup) {
    key.append("Saved groups");
    for (const { id } of groups.slice(0, 24)) swatch(groupColor(id), "#" + id);
    if (groups.length > 24) key.append(" \xB7 " + (groups.length - 24) + " more");
    swatch(overlapColor, "Shared cell");
  } else {
    key.append("Peak SNR (dB)");
    for (const [db] of detectionScale) swatch(detectionColor(db), String(db) + (db === 40 ? "+" : ""));
  }
  if (focus) key.append(" \xB7 Inspecting #" + focus + " \xB7 updates paused");
}
function focusGroup() {
  const plot = plots.get("detectionOriginal");
  if (!plot?.spec.savedCells) return;
  const bounds = groupBounds(plot.spec.field, plot.spec.savedCells, Number(picker.value));
  plot.viewport.reset();
  if (bounds) plot.viewport.zoom_box(...bounds);
  void drawDetectionOverview();
  if (!bounds) void refreshDetectionOverview();
}
picker.onchange = focusGroup;
for (const [button, step] of [["prevGroup", -1], ["nextGroup", 1]]) {
  $(button).onclick = () => {
    const n = picker.options.length - 1;
    if (!n) return;
    picker.selectedIndex = picker.selectedIndex === 0 ? step === 1 ? 1 : n : 1 + (picker.selectedIndex - 1 + step + n) % n;
    focusGroup();
  };
}
isolate.onchange = $("meteorColor").onchange = () => void drawDetectionOverview();
var modePacket;
function showDownload(file) {
  $("mfDownload").href = "detection/" + file;
  $("mfDownload").hidden = false;
}
async function refreshDetectionOverview() {
  if (isEchoView() || picker.value) return;
  const view = $("detectionView").value, file = view === "live" ? "overview.json" : "mesomode.json";
  try {
    const packet = await json("detection/" + file);
    if (view !== $("detectionView").value || picker.value) return;
    modePacket = packet;
    await drawDetectionOverview();
    if (view === $("detectionView").value) showDownload(file);
  } catch (error) {
    if (view === $("detectionView").value) message("detectionOverviewStatus", "Matched-filter view delayed \xB7 " + error.message);
  }
}
async function drawDetectionOverview() {
  const d = modePacket;
  if (!d || isEchoView()) return;
  const selected = $("detectionOverviewBeam").value;
  const { values, cells, groups } = detectionField(d, selected);
  const count = groups.length, byGroup = $("meteorColor").value === "group";
  const focus = Number(picker.value);
  if (byGroup) cells.sort((a, b) => a[2].length - b[2].length);
  else cells.sort((a, b) => Math.max(...a[2].map((m) => m[1])) - Math.max(...b[2].map((m) => m[1])));
  picker.replaceChildren(new Option("All groups", ""), ...groups.map(({ id, size }) => new Option("#" + id + " \xB7 " + size + " cells", String(id))));
  picker.value = focus ? String(focus) : "";
  $("prevGroup").disabled = $("nextGroup").disabled = !count;
  isolate.disabled = !focus;
  if (!focus) isolate.checked = false;
  updateGroupKey(groups, focus, byGroup);
  await draw("detectionOriginal", {
    bounds: [d.x[0], d.y[0], d.x.at(-1), d.y.at(-1)],
    xlabel: "Time (UTC)",
    ylabel: "Slant range (km)",
    utc_origin_seconds: d.epoch_unix_s,
    series: [],
    savedCells: cells,
    focus,
    isolated: isolate.checked,
    byGroup,
    field: { x: d.x, y: d.y, values, limits: [d.display_floor_db, 20], palette: "gray_r", missing_color: "#e1e9ef", label: "Search peak above background (dB)" }
  });
  const seconds = d.end_unix_s - d.epoch_unix_s;
  const delay = " \xB7 " + age(new Date(d.end_unix_s * 1e3).toISOString()) + " old" + (d.represented_pulses ? " \xB7 " + d.represented_pulses.toLocaleString() + " pulses" : "");
  $("detectionOverviewStatus").classList.toggle("stale", Date.now() / 1e3 - d.end_unix_s > 900);
  message("detectionOverviewStatus", `${utc(d.epoch_unix_s)} to ${utc(d.end_unix_s).slice(11)} \xB7 ${seconds.toFixed(1)} s \xB7 ${count} saved detections in view${delay}`);
}
$("detectionOverviewBeam").onchange = () => {
  const d = modePacket;
  if (picker.value && d && !detectionField(d, $("detectionOverviewBeam").value).groups.some((g) => g.id === Number(picker.value))) {
    picker.value = "";
    plots.get("detectionOriginal")?.viewport.reset();
  }
  void drawDetectionOverview().catch((e) => message("detectionOverviewStatus", e.message));
};
$("detectionView").onchange = () => {
  const echo = isEchoView();
  picker.value = "";
  modePacket = null;
  $("mfDownload").hidden = true;
  for (const id2 of ["detectionEchoControls", "detectionStatus", "detectionReview"]) $(id2).hidden = !echo;
  for (const id2 of ["detectionOverviewControls", "detectionOverviewStatus"]) $(id2).hidden = echo;
  key.hidden = echo;
  message("detectionCaption", echo ? "Darker echoes are stronger. Blue-gray bands mark times with no sampled pulse in this beam." : modeCaption);
  const id = echo ? "detectionStatus" : "detectionOverviewStatus";
  plots.get("detectionOriginal")?.reset();
  message(id, "Loading\u2026");
  const target = echo ? detectionSelected ? loadDetectionFrame() : refreshDetectionDiagnostics() : refreshDetectionOverview();
  void target.catch((e) => message(id, e.message));
};
async function refreshMeteorPositions() {
  try {
    const d = await json("detection/positions.json");
    const extent = d.points.reduce((limit, [x, y]) => Math.max(limit, Math.abs(x) * 1.05, Math.abs(y) * 1.05), 46);
    const series = ["-10", "-3"].map((gain, i) => ({
      name: gain + " dB beam gain",
      color: i ? "#7b2f14" : "#b46a06",
      line: true,
      radius: 0,
      line_width: i ? 2 : 1.6,
      points: beamContours[gain].flatMap((line) => [[null, null], ...line])
    }));
    series.unshift({ name: "Fitted meteors", color: "#1264a7", line: false, radius: 1.35, points: d.points });
    await draw("meteorPositions", {
      bounds: [-extent, -extent, extent, extent],
      equal_aspect: true,
      xlabel: "East\u2013west position (km)",
      ylabel: "North\u2013south position (km)",
      series
    });
    const delay = Date.now() / 1e3 - d.end_unix_s > 1800 ? " \xB7 Position feed delayed" : "";
    message("meteorPositionsStatus", `${utc(d.start_unix_s)} to ${utc(d.end_unix_s)} \xB7 ${d.points.length} saved fits${delay}`);
  } catch (error) {
    message("meteorPositionsStatus", `Meteor positions unavailable: ${error.message}`);
  }
}
$("latestMF").onclick = () => {
  $("detectionView").value = "live";
  $("detectionView").onchange();
};
$("latestEcho").onclick = () => {
  followLatestEcho = true;
  detectionSelected = "";
  $("detectionView").value = "echo";
  $("detectionView").onchange();
};
void refresh();
setInterval(() => void refresh(), 3e5);
setInterval(() => {
  if (!document.hidden && !refreshing) void refreshBackup();
}, 6e4);
