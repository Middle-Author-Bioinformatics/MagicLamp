"""Progress must remain live during tools and must not claim premature success."""
from contextlib import redirect_stderr
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from latest import engine
from latest.progress import Progress


class ProgressTests(unittest.TestCase):
    def test_eta_uses_finished_sample_times_and_waits_for_final_reports(self):
        now = [0]
        stream = io.StringIO()
        progress = Progress('AMRGenie', 2, stream=stream, clock=lambda: now[0])
        progress.begin_sample('first.faa')
        self.assertIn('ETA calculating', stream.getvalue())
        now[0] = 10
        progress.finish_sample()
        progress.begin_sample('second.faa')
        self.assertIn('50.0%', stream.getvalue())
        self.assertIn('ETA ~00:00:10', stream.getvalue())
        now[0] = 14
        progress.render()
        self.assertIn('ETA ~00:00:06', stream.getvalue())
        now[0] = 22
        progress.render()
        self.assertIn('ETA re-estimating', stream.getvalue())
        progress.finish_sample()
        progress.set_stage('Writing reports')
        progress.render()
        self.assertIn('99.9%', stream.getvalue())
        self.assertNotIn('100.0%', stream.getvalue())
        progress.close(success=True)
        self.assertIn('100.0%', stream.getvalue())
        self.assertIn('Complete', stream.getvalue().splitlines()[-1])

    def test_heartbeat_continues_during_external_command_and_stops(self):
        stream = io.StringIO()
        progress = Progress('AMRGenie', 1, stream=stream, interval=.02)
        progress.start()
        try:
            progress.begin_sample('slow.faa')
            progress.set_stage('HMM search')
            subprocess.run([sys.executable, '-c', 'import time; time.sleep(.15)'], check=True)
        finally:
            progress.close(success=False)
        self.assertGreaterEqual(stream.getvalue().count('HMM search'), 2)
        self.assertNotIn('\r', stream.getvalue())
        self.assertNotIn('100.0%', stream.getvalue())
        self.assertIn('Failed during HMM search', stream.getvalue())
        self.assertFalse(progress._thread.is_alive())

    def test_terminal_redraw_and_disabled_mode(self):
        stream = io.StringIO()
        stream.isatty = lambda: True
        progress = Progress('GramGenie', 1, stream=stream)
        progress.begin_sample('sample\x1b.faa')
        progress.set_stage('HMM search')
        progress.close(success=True)
        self.assertIn('\r', stream.getvalue())
        self.assertNotIn('\x1b', stream.getvalue())
        self.assertTrue(stream.getvalue().endswith('\n'))
        quiet = io.StringIO()
        progress = Progress('AMRGenie', 1, stream=quiet, enabled=False)
        progress.start()
        progress.begin_sample('sample.faa')
        progress.finish_sample()
        progress.close(success=True)
        self.assertEqual(quiet.getvalue(), '')
        self.assertIsNone(progress._thread)

    def test_report_failure_does_not_print_success(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root/'input';inputs.mkdir()
            (inputs/'sample.faa').write_text('>zero\n'+'A'*150+'\n')
            stream = io.StringIO()
            args = ['-bin_dir', str(inputs), '-bin_ext', 'faa', '--orfs', '-out', str(root/'output')]
            with redirect_stderr(stream), \
                 mock.patch.object(engine.shutil, 'which', return_value='hmmsearch'), \
                 mock.patch.object(engine, 'tool_version', return_value='test'), \
                 mock.patch.object(engine, 'search', return_value=[]), \
                 mock.patch.object(engine, 'write_outputs', side_effect=OSError('report write failed')):
                self.assertEqual(engine.main('AMRGenie', args), 1)
            self.assertNotIn('100.0%', stream.getvalue())
            self.assertIn('Failed during Writing reports', stream.getvalue())
            self.assertEqual(json.loads((root/'output/run.json').read_text())['status'], 'failed')
            self.assertFalse(any(t.name=='magiclamp-progress' for t in threading.enumerate()))

    @unittest.skipUnless(shutil.which('hmmsearch'), 'Real HMMER required')
    def test_cli_progress_and_silencing_preserve_the_same_reports(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root/'input';inputs.mkdir()
            (inputs/'zero.faa').write_text('>zero\n'+'A'*150+'\n')
            for label, flags in [('normal', []), ('quiet', ['--no-progress'])]:
                result = subprocess.run([sys.executable, str(ROOT/'MagicLamp.py'), 'AMRGenie',
                    '-bin_dir', str(inputs), '-bin_ext', 'faa', '--orfs', '-out', str(root/label), *flags],
                    text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('AMRGenie results:', result.stdout)
                if flags:
                    self.assertEqual(result.stderr, '')
                else:
                    self.assertIn('100.0%', result.stderr)
                    self.assertIn('1/1 samples', result.stderr)
            for name in ['summary.csv', 'amr_category_summary.csv', 'amr_marker_summary.csv']:
                self.assertEqual((root/'normal'/name).read_bytes(), (root/'quiet'/name).read_bytes())


if __name__ == '__main__':
    unittest.main()
