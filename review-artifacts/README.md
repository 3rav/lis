# Verified incremental review diff

Base (PR #324): cf4abb955624d926474fcca880f0d6ea0073280a
Head: 2518c88b652a024dd300cd9a6f0382fadee02322

All hunks reconstructed against the original file contents and verified against the target file contents. 9 files, 850 additions, 5 deletions.

Use git apply --check fea-certified-ap-full.diff on the exact base before applying. This review artifact branch is not the feature branch.

- doc/fea-embedding-integration.md: +96 -0
- examples/fea_embedding/README.md: +2 -0
- examples/fea_embedding/embedding_real64.c: +50 -1
- include/lis_abi.h: +1 -0
- include/lis_matrix_materialize.h: +91 -0
- src/matrix/lis_matrix_materialize.c: +391 -0
- src/system/lis_abi.c: +2 -1
- test/testabi.c: +3 -2
- test/testmatrixautosession.c: +214 -1
