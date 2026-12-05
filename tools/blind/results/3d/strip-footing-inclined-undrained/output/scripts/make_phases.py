"""Build Tellus3D phase list: for each (V0,H0) pair a plastic phase from the initial state then a safety (c-reduction) phase."""
import json, sys
pairs = json.loads(sys.argv[1])   # [[Vq, Hq], ...] in kPa on the 2 m wide footing
ph = []
for Vq, Hq in pairs:
    i = len(ph)
    ph.append({"calc": "plastic", "head": -20, "layers_on": [True], "loads": [[True, -Vq], [Hq != 0, Hq]],
               "name": f"V{Vq}_H{Hq}", "start_from": "Initial phase", "volumes_on": [True, True]})
    ph.append({"calc": "safety", "head": -20, "layers_on": [True], "loads": [[True, -Vq], [Hq != 0, Hq]],
               "name": f"SRM_V{Vq}_H{Hq}", "start_from": i, "volumes_on": [True, True]})
print(json.dumps({"phases": ph}))
