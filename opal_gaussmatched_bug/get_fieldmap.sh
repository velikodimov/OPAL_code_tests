#!/usr/bin/env bash
# Downloads the PSI Injector 2 field map of the OPAL manual's tutorial into fieldmap/
# (OPALX-project/opal-manual, sections/tutorial/examples/Fieldmaps/ZYKL9Z.NAR, at the commit
# used for this study). Run from this folder: ./get_fieldmap.sh
COMMIT=d3e6eb2c788cf4074fa176ed2ac39d05da1052ed   # opal-manual master, 24 July 2026
curl -fL -o fieldmap/ZYKL9Z.NAR \
  "https://raw.githubusercontent.com/OPALX-project/opal-manual/$COMMIT/sections/tutorial/examples/Fieldmaps/ZYKL9Z.NAR"
