# Dependency releases

During migration, exact workspace pins for Scientific Workflow, Wishbone and Wishbone Physics may point to local checkouts. Use `python3 tools/check_releases.py --migration` to check those sources. Update the lockfile and test CPU and CUDA with `--locked`.

Before a release, switch all upstream packages to crates.io, remove local overrides and run `python3 tools/check_releases.py`. Require a single unyanked version of each locked suite crate, matching the published checksum, and exact pins for direct dependencies. The offline option checks only the local registry lock and manifests. Keep earlier releases available. Never yank an earlier version as a migration step.

Keep the numerical models independent of Workflow. Each study owns its inputs, sweep, analysis and compute settings. Each campaign investigates one scientific question through self-contained studies. Keep data dependencies inside the Workflow study. Use the same objectives for full and quick runs. Report GPU initialization separately from numerical dispatch counts.
