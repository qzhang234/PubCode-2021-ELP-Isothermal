#!/bin/bash
export PATH=/home/beams/8IDIUSER/bin:$PATH
Q=/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/babnigg202110_nexus_Sq270_Dq27_Sphi8_Dphi1_Q0p0032_Lin_CrossRm.hdf
rm -f /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/c_*; split -l 12 -d -a 3 /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/filelist.txt /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/c_
echo "start $(date "+%F %T")" > /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/progress.log
ls /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/c_* | xargs -P 4 -I{} bash -c "boost_corr_bin -r \$(tr \"\\n\" \" \" < {}) -q $Q -o /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/reprocess_results -i -2 -t Multitau --crop-ratio-threshold 0.5 -w >> /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/boost.log 2>&1; echo \"\$(date +%T) {} rc=\$?\" >> /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/progress.log"
echo "done $(date "+%F %T")" >> /gdata/s8id-dmdtn/2021-3/babnigg202110_nexus/correlation_run_empties/progress.log
