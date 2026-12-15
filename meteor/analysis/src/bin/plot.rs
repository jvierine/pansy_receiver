use anyhow::{ensure, Result};
use std::path::Path;

fn main() -> Result<()> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() >= 4 && args[1] == "calibrate-cuts" {
        return meteor_analysis::observations::calibration(
            Path::new(&args[2]),
            Path::new(&args[3]),
            &args[4..],
        );
    }
    if args.len() == 5 && args[1] == "refine-cut" {
        let m = meteor_analysis::observations::process(
            Path::new(&args[2]),
            Path::new(&args[3]),
            Path::new(&args[4]),
        )?;
        return meteor_analysis::plotting::refined_cut_figure(&m, Path::new(&args[4]));
    }
    if args.len() == 4 && args[1] == "cut" {
        return meteor_analysis::plotting::cut_figure(Path::new(&args[2]), Path::new(&args[3]));
    }
    if args.len() == 4 && args[1] == "mst" {
        return meteor_analysis::plotting::mst_figure(Path::new(&args[2]), Path::new(&args[3]));
    }
    if args.len() == 4 && args[1] == "radiants" {
        return meteor_analysis::plotting::radiant_figure(Path::new(&args[2]), Path::new(&args[3]));
    }
    ensure!(
        args.len() == 3,
        "Usage: meteor-plot ANALYSIS_DIRECTORY FIGURE_DIRECTORY"
    );
    meteor_analysis::plotting::plot_run(Path::new(&args[1]), Path::new(&args[2]))
}
