# Local container development

The dev container uses the root `Dockerfile` and the same environment as CI.
Open the repository with VS Code's “Reopen in Container”, or follow
[the Docker guide](../docs/docker.md) for command-line builds and tests.

The image targets Linux x86_64. Apple Silicon requires amd64 emulation.
The workspace is installed in editable mode at container creation; run
`sh scripts/test_offline.sh` from the repository root. D-Wave submissions
are disabled in pytest unless `--run-dwave` is explicitly supplied.
