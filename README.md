# Einstein Gravity Lab

Experimental Rust MCP server for reproducible computational astrophysics.

## MVP
The MCP server uses the official Rust SDK and local stdio transport. It exposes `run_command`, which runs shell programs exclusively inside an ephemeral, rootless Podman worker with a persistent, dedicated named volume at `/lab`. No host project directory, credentials, SSH agent, or container socket is mounted. The worker has no network, a read-only root filesystem, dropped capabilities, no-new-privileges, and CPU, memory, process, per-file and execution-time limits. Commands execute serially. Output is capped.

The worker initially provides Python and NumPy. Lean, Rust tooling inside the worker, immutable datasets, job scheduling, and HTTP/OAuth integration are later milestones.

## Local setup (Linux)
Use a dedicated unprivileged OS account, rootless Podman and cgroup v2. Never run the MCP server as root. Verify the isolation and configure an aggregate disk quota before allowing untrusted or unattended use. Containers share the host kernel: for stronger isolation, run the entire setup in a dedicated VM.

```sh
podman build -t localhost/einstein-worker:0.1 -f Containerfile .
podman volume create einstein-gravity-work
cargo build --release
```

Launch `target/release/einstein-gravity-lab` as a local stdio MCP server. Do not expose it directly to the Internet. Remote access requires authenticated transport, authorization, rate limits and review.

## Scientific objectives
- Reproduce published numerical results using immutable input datasets and traceable software versions.
- Investigate discrepancies before claiming errors in publications.
- Test falsifiable hypotheses on independent observations; record negative results as well.
- Formalize relevant mathematical claims in Lean 4.

## Status
Prototype, not yet compiled or security-reviewed. No scientific discovery or commercial validation is claimed. Codex Security and independent runtime isolation tests are required before deployment.
