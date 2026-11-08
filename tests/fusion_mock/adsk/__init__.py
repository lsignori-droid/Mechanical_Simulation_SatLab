"""A small stand-in for Fusion's `adsk` API, enough to run fusion/GGSimBoom outside Fusion.

It is not Fusion: it models only the calls the script makes, with the signatures from the Fusion API
reference, and computes mass properties analytically from the sketch dimensions (box, round-ended
slot with holes, cylinder) so the whole build -> pose -> measure -> compare path can be tested.
"""
from . import core, fusion  # noqa: F401

_state = {"events": 0}


def doEvents():
    _state["events"] += 1
