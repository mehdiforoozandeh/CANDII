"""Import check for the pilot code on the node (python 3.7 env)."""
import sys
sys.path.insert(0, "/localscratch/mfa76/epi4d_pilot/code/pilot")
import pilot_run as p  # noqa: E402
for e in sys.argv[1:]:
    print(p.experiment(e))
from onion_data import extended_counts  # noqa: E402,F401
print("imports ok; sizes", len(p.sizes_main()))
