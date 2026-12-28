"""Run run_study.py with the ISL (S3) landing moved to another gateway, e.g. Thessaloniki_GR.
Usage: python run_s3gw.py <GATEWAY> <run_study args...>"""
import sys
from leo_tr import config as C
gw = sys.argv.pop(1)
assert gw in C.GATEWAYS, gw
C.SCENARIOS["S3_isl"]["gateway"] = gw
import run_study
run_study.main()
