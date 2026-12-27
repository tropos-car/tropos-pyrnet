import logging
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from click.testing import CliRunner

from pyrnet import log_to_file


class TestLogging(unittest.TestCase):
    def test_log_to_file_restores_logging_on_error(self):
        logger = logging.getLogger('pyrnet')
        level = logger.level
        handlers = logger.handlers.copy()
        root_handlers = logging.getLogger().handlers.copy()
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'run.log'
            with self.assertRaises(ValueError), log_to_file(path):
                logging.getLogger('pyrnet.logger').debug('reading records')
                raise ValueError('invalid records')
            self.assertIn('reading records', path.read_text(encoding='utf-8'))
            self.assertEqual(logger.level, level)
            self.assertEqual(logger.handlers, handlers)
            self.assertEqual(logging.getLogger().handlers, root_handlers)

    def test_log_file_is_scoped_to_each_invocation(self):
        from pyrnet.click import cli, pyrdata

        def skip_file(*args, **kwargs):
            logging.getLogger('pyrnet.data').debug('skipping measurement µ')

        runner = CliRunner()
        command = ['process', 'l1b', 'input.nc', '.']
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(directory.name)
        with (
            patch.object(pyrdata, 'get_config', return_value={'global_attrs': {}}),
            patch.object(pyrdata, 'to_l1b', side_effect=skip_file),
        ):
            Path('logs').mkdir()
            custom = Path('logs/run.log')
            default = Path('pyrnet.log')
            result = runner.invoke(cli, ['--log-file', str(custom), *command])
            self.assertEqual(result.exit_code, 0, result.output)
            self.assertFalse(default.exists())
            content = custom.read_text(encoding='utf-8')
            self.assertIn('pyrnet.click INFO:start l1a->l1b: input.nc', content)
            self.assertIn('pyrnet.data DEBUG:skipping measurement µ', content)

            result = runner.invoke(cli, command)
            self.assertEqual(result.exit_code, 0, result.output)
            self.assertEqual(custom.read_text(encoding='utf-8'), content)
            self.assertEqual(default.read_text(encoding='utf-8').count('skipping measurement'), 1)
