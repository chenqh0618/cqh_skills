#!/usr/bin/env python3
"""Select mouse lung panels by ordered types or whole cell classes."""
if __package__:
    from .lung_panels import ASSETS, LungPanels, _combine
else:
    # Resolve relative to the skill even when loaded by absolute filename.
    from importlib.util import module_from_spec, spec_from_file_location
    from pathlib import Path

    _spec = spec_from_file_location("lung_panels", Path(__file__).resolve().with_name("lung_panels.py"))
    _panels = module_from_spec(_spec)
    _spec.loader.exec_module(_panels)
    ASSETS, LungPanels = _panels.ASSETS, _panels.LungPanels
    _combine = _panels._combine


_selector = LungPanels("Mus musculus")
PANELS = _selector.paths
PRESET = EPITHELIAL_PRESET = PANELS["epithelial"]
IMMUNE_PRESET = PANELS["immune"]
STROMAL_PRESET = PANELS["stromal"]
ENDOTHELIAL_PRESET = PANELS["endothelial"]
select_panels = _selector.select_panels
main = _selector.main


if __name__ == "__main__":
    main()
