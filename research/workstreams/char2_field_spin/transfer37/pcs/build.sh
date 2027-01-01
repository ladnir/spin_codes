#!/bin/bash
source env.sh
cd hc
timeout 180 cargo build --offline --locked --release --no-default-features --features "$features" --bin pcs37 >../build.log 2>&1 || { tail -70 ../build.log; exit 1; }
sha256sum target/release/pcs37
