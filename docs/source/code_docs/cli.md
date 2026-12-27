# PyrNet CLI

Processing of PyrNet data from raw -> l1a -> l1b data level and other usage of other utilities can be done using the
commandline interface (CLI).
After installation of the PyrNet python module, ```pyrnet``` can be evoked from the command line
from which functions defined in ```click.py``` can be used.

## Logging

The CLI appends PyrNet messages to `pyrnet.log` in the working directory by default.
Use `--log-file` before the command to choose a different file in an existing directory:

```shell
pyrnet --log-file logs/run.log process l1b input.nc output/
```

Importing PyrNet no longer configures the root logger or creates a log file. In Python,
use your application's logging configuration or enable file logging for a block:

```python
import pyrnet
from pyrnet import data

with pyrnet.log_to_file("logs/run.log"):
    dataset = data.to_l1b("input.nc")
```

## Processing

### Data level

### Configuration


## Conversion

### MESOR

## Utility

### Box, serial number and calibration lookup