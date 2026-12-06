"""Where the pipeline keeps its results, grouped by study (see the repository README)."""
import os

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(CFD)
RESULTS = os.path.join(CFD, "results")
DENTICLES = os.path.join(RESULTS, "1_denticles_generic_waveform")   # round 1: denticles, coarse mesh, generic waveform
MESH_CHECK = os.path.join(RESULTS, "2_mesh_check_generic_waveform")  # medium-mesh check, generic waveform
LAD = os.path.join(RESULTS, "3_lad_waveform")                        # medium mesh, real LAD waveform (current)
STRUCTURAL = os.path.join(RESULTS, "4_structural")                   # crown strength test, crimp and expand
CAD = os.path.join(ROOT, "cad")
