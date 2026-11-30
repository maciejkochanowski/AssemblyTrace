#!/bin/bash
cd "$(dirname "$0")/.."
ps -o pid,etime,time,args -u $USER | grep -E 'bench|attribution' | grep -v grep
ls -la ../bench/ ../bench/small 2>/dev/null
tail -5 ../bench_small.log
