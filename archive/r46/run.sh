#!/bin/bash
# run a script from this folder in isolated mode (-I), with only this folder added to the import path
R=$(cd "$(dirname "$0")" && pwd)
S=$1; shift
python3 -I -c "import sys, runpy; sys.path.insert(0, '$R'); sys.argv = ['$S'] + sys.argv[1:]; runpy.run_path('$R/$S', run_name='__main__')" "$@"
