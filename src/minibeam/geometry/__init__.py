"""Compose electronFLASH components in a caller-owned OpenGATE simulation."""

from .applicators import Applicator, Bore, add_applicator, add_collimator
from .frames import Frame
from .reference import Head, add_head, add_reference_applicator

__all__ = [
    'Frame', 'Head', 'Applicator', 'Bore', 'add_head', 'add_reference_applicator',
    'add_applicator', 'add_collimator',
]
