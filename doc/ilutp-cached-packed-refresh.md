# Cached packed refresh scheduling (research)

Enable LIS_ILUTP_EXPERIMENTAL_CACHED_PACKED_REFRESH with PACKED_REFRESH,
DIRECT_FP32, BOUNDED_PATTERN and PARALLEL_PACKED in an OpenMP build.
Existing explicit packed reuse=1 is unchanged. No public ABI change.

An optional per-session numeric plan retains lower packed offsets,
dependency level offsets and row order, per-level work estimates and
the team choice keyed by effective team cap (requested threads,
processor count, additional 64 MiB numeric scratch cap).
The first eligible refresh creates the plan lazily; subsequent
eligible refreshes reuse it. Cold factorization does not hand its
temporary plan to the session. One-thread and nested calls bypass
planning. Work estimates are structural because the original CSR
and retained pattern are checked before each refresh. Team selection
is recomputed only when the effective cap changes. Actual OpenMP team
size may differ from the selected maximum. Scratch and masks remain
per-call; optional allocation failure before writes uses serial
numeric fallback. Retained metadata is destroyed with the attached
private state, including after failed refresh. No simultaneous
refresh/apply on the same preconditioner.

The cache adds O(n) storage, separate from the triangular plan.
It does not cache inverse permutation or upper offsets in this
revision. No full-sized FP64 numeric factors are allocated.
Trace PACKED_PLAN includes cached and cached_team flags.
Existing failure and exact factor tests are retained, plus a block
case with changes of requested thread count and cached scratch
allocation failure. CI compares cached and uncached builds on the
same runner: 72 processes, 216 certified refreshed solves, dense
blocks and anisotropic 20^3/30^3, MD modes 2/3, 2/4 requested threads,
three repetitions and alternating policy order. Timing refresh_s
averages three updates including the first plan build. The reference
rebuilds coexist with refreshed factors, so peak RSS is not a
production one-factor memory bound. No private FEA, TSan or adaptive
sequence qualification.
