"""Compatibility geometry preview using the shared simulation configuration."""
from .workflow import preview


def preview_setup(values,repo,task='water-box'):
    settings=dict(values)
    settings.setdefault('target','water')
    settings.setdefault('source-model','exit-disc')
    if task=='slab':settings.setdefault('case','film17')
    return preview(settings,repo)
