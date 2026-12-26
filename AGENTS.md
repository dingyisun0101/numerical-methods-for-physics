# Dependency releases

Use crates.io versions for Scientific Workflow and the staged-science suite throughout this project. Keep paths local to this workspace. Do not use Git revisions, sibling checkouts or Cargo patches for upstream packages.

When a project needs a new upstream change, test and publish the upstream crates in dependency order. Verify each selected version is available and unyanked in the registry and matches its lockfile checksum before starting downstream implementation. After verifying each replacement, yank its superseded release and check both registry records before continuing to downstream implementation. Keep release changes separate from unrelated local edits. Pin the direct versions, refresh Cargo.lock and test both the CPU and CUDA builds with `--locked`.

Run `python3 tools/check_releases.py` after updating the lockfile to verify the selected versions and checksums. The offline option checks local sources and pins only.

Keep the numerical models independent of Workflow. Each study owns its inputs, sweep, analysis and compute settings. Each campaign investigates one scientific question through self-contained studies. Keep data dependencies inside the Workflow study. Use the same objectives for full and quick runs. Report GPU initialization separately from numerical dispatch counts.
