"""Non-planar printing for stock OrcaSlicer, as a slicing-pipeline plugin.

Everything except :mod:`nonplanar_orca.adapter` and the UI capabilities is a
pure numpy/shapely core that never imports ``orca`` and is tested offline.

The official version, its source and its guide: https://github.com/AnteDfff5/non-planar-orca-slicer-plugin

Copyright (C) 2026 AnteDfff5, with Claude as co-author.
Licensed under the GNU Affero General Public License v3.0 or later.
"""

__version__ = "0.1.6"
__author__ = "AnteDfff5 (co-author: Claude)"
#: where the plugin comes from: the settings window and the installed file's header say it
HOME = "https://github.com/AnteDfff5/non-planar-orca-slicer-plugin"
#: whose ideas are in the plugin, as the About box names them (README's Credits say what came from whom)
IDEAS_FROM = ("PancakeSlicer", "Unlayered Slicer", "Steven McCulloch", "Janis A. Andersons", "Dennis Klappe", "Nicolai Wachenschwan", "CNC Kitchen",
              "Ahlers and others", "fich-l", "RotBot", "Rene K. Mueller", "Yigit and Lazoglu", "Song, Ray, Sokolov and Lefebvre", "adob", "OrcaSlicer",
              "Augustuluss")
#: which build this is (the single-file build stamps a short hash of its sources; "dev" when run from the repo)
BUILD = "dev"
#: the installed file's name without .py (set by the single-file build): Orca's key for the plugin
PLUGIN_KEY = ""
