#!/bin/bash
# wait for the current worker of dataset $1 to end, then continue with more files (keeps total workers at 2)
cd /path/to/project/campaigns/multidiff/verify
ds=$1; shift
while pgrep -f "skim_raw.py $ds" > /dev/null; do sleep 5; done
~/.venvs/cmsod/bin/python skim_raw.py $ds "$@" >> skim_more_$ds.log 2>&1
