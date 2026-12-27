import logging
from contextlib import contextmanager
from importlib.metadata import version, PackageNotFoundError
from os import PathLike

try:
    __version__ = version("pyrnet")
except PackageNotFoundError:
    # package is not installed
    pass


@contextmanager
def log_to_file(filename: str | PathLike[str]):
    """Append PyrNet debug and higher-level messages to a file for this context."""
    logger = logging.getLogger(__name__)
    previous_level = logger.level
    handler = logging.FileHandler(filename, encoding='utf-8')
    handler.setFormatter(logging.Formatter('%(asctime)s %(name)s %(levelname)s:%(message)s'))
    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG)
    try:
        yield
    finally:
        logger.setLevel(previous_level)
        logger.removeHandler(handler)
        handler.close()
