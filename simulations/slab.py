"""Legacy slab entry point using the shared Full beamline / Disc transport."""
from minibeam.simulation.workflow import build, main as workflow_main


def main(default_source_model='exit-disc', default_applicator=None, default_physics='standard', water_box=False):
    defaults=dict(source_model=default_source_model,physics=default_physics)
    if not water_box and default_source_model!='phase-space':defaults['case']='film17'
    if default_applicator:defaults['applicator']=default_applicator
    if default_source_model=='phase-space':defaults.update(threads=1,replay_threads=1)
    workflow_main(defaults=defaults)


if __name__=='__main__':main()
