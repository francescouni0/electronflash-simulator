"""Compatibility entry point for the consolidated Gate workflow.

The former egs-machine command alias selects the H/C/O Full beamline.
Archived EGS inputs remain reference files and are never executed here.
"""
from .workflow import arguments, normalize, validate, preview, build, main
