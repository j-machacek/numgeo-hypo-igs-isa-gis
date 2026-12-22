#> author: Jan Machacek, jan-machacek@outlook.com
#>* 22.12.2026, J. Machacek - Write one source file for Abaqus
"""Write user.for and the included files to one source file. Runs with Python 3 and with the Python of Abaqus."""
from __future__ import print_function
import io
import os
import re
import sys

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src')
if len(sys.argv) != 2:
    sys.exit('Usage: python tools/bundle.py OUTPUT.for')
if os.path.exists(sys.argv[1]):
    sys.exit('File exists: ' + sys.argv[1])


def read(name):
    with io.open(os.path.join(SRC, name), encoding='utf-8') as stream:
        return stream.read()


text = re.sub(r"(?m)^include '(.+)'$", lambda match: read(match.group(1)), read('user.for'))
with io.open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as stream:
    stream.write(text)
print('Wrote ' + sys.argv[1])
