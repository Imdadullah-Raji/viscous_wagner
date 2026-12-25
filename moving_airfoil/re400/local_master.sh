#!/bin/bash
# Re 400 local share (2026-12-25): HS0.01 (dense) -> HS0.005 -> HS0.02 -> Re 400 static extension 6000 -> 12000
cd "$(dirname "$(readlink -f "$0")")" || exit 1
echo $$ > local_master.pid
./local_chain.sh
