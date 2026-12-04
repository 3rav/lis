# Local benchmark worker export

This workflow builds portable static Linux x86-64 workers for local
qualification of user-owned matrices. The workflow never receives
private data, credentials, paths, or results. Artifacts contain only
compiled public repository code, its tuning scripts, build provenance,
and generated synthetic qualification results. Separate index/numeric
ranking builds use identical structural and numeric options otherwise.

After downloading an artifact locally, verify SHA256SUMS, chmod +x
budget-worker, and use the included tuning script with a local matrix
and optional actual RHS. Never upload user-owned data or local reports
to public Actions. The exported worker is cold-start only; sequence
qualification and eigenproblem tests require separate local drivers.
