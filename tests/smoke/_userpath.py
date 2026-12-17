"""Import first in a smoke script: CloudCompare's embedded Python skips the user site, where the deps
(scipy...) live after `python.exe -m pip install --user` (main_gui.py does the same in _add_runtime_packages)."""
import os
import site

if os.path.isdir(site.getusersitepackages()):
    site.addsitedir(site.getusersitepackages())
