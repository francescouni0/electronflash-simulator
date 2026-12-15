"""Full lab beamline with the approved H/C/O material; open field by default."""
from minibeam.simulation.workflow import main

if __name__=='__main__':main(defaults=dict(source_model='full-machine'))
