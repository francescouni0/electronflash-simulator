"""Replay an existing target-free post-collimator beam into water."""
from minibeam.simulation.workflow import main

if __name__=='__main__':main(defaults=dict(source_model='phase-space',threads=1,replay_threads=1))
