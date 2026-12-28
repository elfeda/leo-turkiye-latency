"""Run run_study.py with Istanbul as the destination (S3 lands at Gebze)."""
import sys
from leo_tr import config as C
C.TARGET_NAME = "Istanbul"; C.TARGET = (41.01, 28.98)
C.SCENARIOS["S3_isl"]["gateway"] = "Gebze_TR"
import run_study
run_study.main()
