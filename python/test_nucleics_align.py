# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
"""Tests of python/nucleics_align.py against the built tools.

python/test_nucleics_align.py
url: https://github.com/DanielTillett/nucleics-align
license: BSD 3-Clause, see LICENSE

Run from the repository root after make: python3 -m unittest discover python
"""

import os
import random
import subprocess
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nucleics_align as na  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir)
INPUT = os.path.join(ROOT, "tests", "cli", "input")


def run_pipe_test(method):
    """Keep a pipe deadlock from hanging the test suite."""
    result = subprocess.run([sys.executable, os.path.abspath(__file__), method.__qualname__],
                            timeout=15, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True)
    if result.returncode:
        raise AssertionError(result.stdout)


def tool_output(name, *args, stdin=None):
    """What the tool prints itself, to compare with."""
    exe = os.path.join(ROOT, "bin", name)
    return subprocess.run([exe] + list(args), input=stdin, text=True,
                          capture_output=True).stdout


def random_pairs(n, seed=1, alphabet="ACGT"):
    rng = random.Random(seed)
    pairs = []
    for _ in range(n):
        a = "".join(rng.choice(alphabet) for _ in range(rng.randrange(1, 300)))
        b = "".join(c if rng.random() > 0.1 else rng.choice(alphabet)
                    for c in a if rng.random() > 0.03)
        pairs.append((a, b or "A"))
    return pairs


class StreamingTest(unittest.TestCase):
    def test_pair_failure_with_open_pipe(self):
        for name in ("needleman_wunsch", "smith_waterman"):
            with self.subTest(tool=name):
                args = [os.path.join(ROOT, "bin", name), "--threads", "4",
                        "--substitution_pairs", os.path.join(INPUT, "ac_pairs.txt"),
                        "--file", "-"]
                with subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                      stderr=subprocess.PIPE) as proc:
                    try:
                        # Fill zlib's input buffer but leave the writer open.
                        proc.stdin.write(b"ACGA\nACA\n".ljust(8192, b"\n"))
                        proc.stdin.flush()
                        self.assertEqual(proc.wait(timeout=10), 1)
                        self.assertIn(b"Unknown character pair", proc.stderr.read())
                        self.assertEqual(proc.stdout.read(), b"")
                    finally:
                        if proc.poll() is None:
                            proc.kill()


class NeedlemanWunschTest(unittest.TestCase):
    def test_one_pair(self):
        aln = na.NeedlemanWunsch().align("ACGT", "AGT")
        self.assertEqual((aln.align_a, aln.markers, aln.align_b, aln.score),
                         ("ACGT", "| ||", "A-GT", -2))

    def test_same_as_tool(self):
        # Every pair as the tool prints it with the same options
        pairs = random_pairs(60)
        fasta = "".join(">a\n%s\n>b\n%s\n" % p for p in pairs)
        for options, kwargs in (
                ([], {}),
                (["--linear"], {"linear": True}),
                (["--freestartgap", "--freeendgap"],
                 {"free_start_gap": True, "free_end_gap": True}),
                (["--match", "2", "--mismatch", "-3", "--gapopen", "-5",
                  "--gapextend", "-2"],
                 {"match": 2, "mismatch": -3, "gap_open": -5,
                  "gap_extend": -2})):
            want = tool_output("needleman_wunsch", "--pretty", "--printscores",
                               *options, "--file", "-", stdin=fasta)
            got = "".join("%s\n%s\n%s\nscore: %d\n\n" % (
                a.align_a, a.markers, a.align_b, a.score)
                for a in na.NeedlemanWunsch(**kwargs).align_pairs(pairs))
            self.assertEqual(got, want, options)

    def test_threads_keep_order(self):
        pairs = random_pairs(200, seed=2)
        one = list(na.NeedlemanWunsch(threads=1).align_pairs(pairs))
        many = list(na.NeedlemanWunsch(threads=4).align_pairs(iter(pairs)))
        self.assertEqual(one, many)
        self.assertEqual([(a.seq_a, a.seq_b) for a in many], pairs)

    def test_score_chunks_keep_output_order(self):
        import tempfile
        # Reuse slots across two full chunks and a short final chunk.
        # Pairs over 2,048 letters use the fallback scorer.
        records = []
        for i in range(2051):
            text = "0123" * (513 if i % 31 == 0 else 4)
            records.append(f">a{i}\n{text}\n>b{i}\n012\n")
        data = "".join(records)
        args = ["--scoreonly", "--printfasta"]
        want = tool_output("needleman_wunsch", *args, "--threads", "1",
                           "--file", "-", stdin=data)
        self.assertEqual(want.count("score:"), len(records))
        with tempfile.NamedTemporaryFile(mode="w") as source:
            source.write(data)
            source.flush()
            got = subprocess.check_output(
                [os.path.join(ROOT, "bin", "needleman_wunsch"), *args,
                 "--threads", "4", "--file", source.name], text=True)
        self.assertEqual(got, want)

    def test_scores(self):
        pairs = random_pairs(40, seed=3)
        nw = na.NeedlemanWunsch()
        self.assertEqual(list(nw.score_pairs(pairs)),
                         [a.score for a in nw.align_pairs(pairs)])
        self.assertEqual(nw.score("ACGT", "AGT"), -2)

    def test_empty_sequences(self):
        nw = na.NeedlemanWunsch()
        got = list(nw.align_pairs([("", ""), ("ACGT", ""), ("", "AG"),
                                   ("ACGT", "AGT")]))
        self.assertEqual([a.score for a in got], [0, -8, -6, -2])
        self.assertEqual((got[1].align_a, got[1].align_b), ("ACGT", "----"))
        free_end = na.NeedlemanWunsch(free_end_gap=True)
        self.assertEqual([a.score for a in free_end.align_pairs(
            [("ACGT", ""), ("", "ACGT")])], [0, 0])

    def test_protein_scoring(self):
        a, b = "MKTAYIAKQRQISFVKSHFSRQ", "MKTAHIAKQRQISFVKSHFSRQ"
        builtin = na.NeedlemanWunsch(scoring="blosum62").align(a, b)
        from_file = na.NeedlemanWunsch(substitution_matrix=os.path.join(
            ROOT, "scoring", "BLOSUM62.txt")).align(a, b)
        self.assertEqual(builtin, from_file)

    def test_wildcards_and_case(self):
        self.assertEqual(na.NeedlemanWunsch(wildcards={"N": 1}).align(
            "ACNT", "ACGT").score, 4)
        self.assertEqual(na.NeedlemanWunsch(case_sensitive=True).align(
            "acgt", "ACGT").score,
            na.NeedlemanWunsch().align("acgt", "xxxx").score)

    def test_tool_error(self):
        # The pair before the failing one still comes out
        nw = na.NeedlemanWunsch(substitution_pairs=os.path.join(
            INPUT, "ac_pairs.txt"))
        it = nw.align_pairs([("ACCA", "ACA"), ("ACGT", "AGT")])
        self.assertEqual(next(it).score, -2)
        with self.assertRaisesRegex(na.AlignmentError, "Unknown character"):
            next(it)

    def test_linear_refused(self):
        nw = na.NeedlemanWunsch(linear=True, gap_open=-300000,
                                gap_extend=-300000)
        it = nw.align_pairs([("acgtacgt", "acgaacgt"), ("a" * 3000, "c" * 3000)])
        self.assertEqual(next(it).score, 5)
        with self.assertRaisesRegex(na.AlignmentError, "--linear"):
            next(it)

    def test_bad_input(self):
        nw = na.NeedlemanWunsch()
        with self.assertRaises(ValueError):
            nw.align("AC GT", "ACGT")
        with self.assertRaises(ValueError):
            nw.align(">ACGT", "ACGT")
        with self.assertRaises(ValueError):
            list(nw.align_pairs([("ACGT", "AGT"), ("A\nC", "AC")]))
        with self.assertRaises(ValueError):
            na.NeedlemanWunsch(scoring="NOPE")
        with self.assertRaises(TypeError):
            na.NeedlemanWunsch(match=1.5)
        with self.assertRaises(FileNotFoundError):
            na.NeedlemanWunsch(substitution_matrix="no/such/file")

    def test_short_pairs_do_not_stall(self):
        run_pipe_test(self._short_pairs)

    def _short_pairs(self):
        nw = na.NeedlemanWunsch()
        scores = nw.score_pairs(("ACGT", "AGT") for _ in range(5000))
        try:
            first = next(scores)
        finally:
            scores.close()
        self.assertEqual(first, nw.score("ACGT", "AGT"))
        self.assertEqual(list(nw.score_pairs([("", "")] * 5000)), [0] * 5000)

    def test_writer_owns_stdin_until_join(self):
        from unittest.mock import patch
        import itertools
        import threading
        owner = []
        popen = subprocess.Popen

        def record_close(*args, **kwargs):
            proc = popen(*args, **kwargs)
            close = proc.stdin.close

            def tracked_close():
                owner.append(threading.current_thread())
                close()

            proc.stdin.close = tracked_close
            return proc

        # Keep input open when the consumer leaves after its first result.
        with patch.object(na.subprocess, "Popen", record_close):
            scores = na.NeedlemanWunsch().score_pairs(
                itertools.repeat(("ACGT" * 40, "AGT" * 40)))
            try:
                next(scores)
            finally:
                scores.close()
        self.assertEqual(len(owner), 1)
        self.assertIsNot(owner[0], threading.current_thread())

    def test_queue_timeout_during_reader_progress(self):
        from unittest.mock import patch
        import queue
        writer = na._PairWriter([], False)
        queued = []

        def resume_consumer(item, timeout):
            if not queued:
                queued.append("timeout")
                writer.reading = ("next", "pair")
                raise queue.Full
            queued.append(item)

        writer.reading = ("prior", "pair")
        with patch.object(writer.sent, "put", resume_consumer), \
                patch.object(writer.sent, "full", return_value=True):
            self.assertTrue(writer._put(na._EMPTY, can_end=True))
        self.assertEqual(queued, ["timeout", na._EMPTY])

    def test_reader_start_failure_reaps_tool(self):
        from unittest.mock import patch
        import threading
        start = threading.Thread.start
        popen = subprocess.Popen
        tools = []

        def record_tool(*args, **kwargs):
            proc = popen(*args, **kwargs)
            tools.append(proc)
            return proc

        def start_writer_only(thread):
            if tools:
                raise RuntimeError("cannot start reader")
            start(thread)

        with patch.object(na.subprocess, "Popen", record_tool), \
                patch.object(threading.Thread, "start", start_writer_only):
            with self.assertRaisesRegex(RuntimeError, "cannot start reader"):
                na.NeedlemanWunsch().score("A", "A")
        self.assertEqual(len(tools), 1)
        self.assertIsNotNone(tools[0].poll())

    def test_stop_early(self):
        # Leaving a batch part-way stops the tool
        it = na.NeedlemanWunsch().align_pairs(random_pairs(500, seed=4))
        next(it)
        it.close()

    def test_wfa_and_linear_above(self):
        # The same scores as the default aligner, through the tool's --wfa,
        # --wfabudget and --linearabove
        pairs = random_pairs(30, seed=6)
        want = [a.score for a in na.NeedlemanWunsch().align_pairs(pairs)]
        for kwargs in ({"wfa": True}, {"wfa": True, "wfa_budget": 100000},
                       {"linear_above": 50}):
            got = [a.score for a in na.NeedlemanWunsch(**kwargs).align_pairs(pairs)]
            self.assertEqual(got, want, kwargs)
        with self.assertRaises(TypeError):
            na.NeedlemanWunsch(wfa_budget="lots")
        with self.assertRaises(ValueError):
            na.NeedlemanWunsch(linear_above=0)

    def test_single_pair_checks_exit_status(self):
        # align() finishes the tool's run: an exit status after the output
        # is still an error (a stand-in tool prints an alignment, then fails)
        import stat
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            fake = os.path.join(d, "needleman_wunsch")
            with open(fake, "w") as f:
                f.write("#!/bin/sh\nprintf 'ACGT\\n| ||\\nA-GT\\nscore: -2\\n\\n'\n"
                        "echo 'Error: late failure' >&2\nexit 3\n")
            os.chmod(fake, os.stat(fake).st_mode | stat.S_IXUSR)
            with self.assertRaisesRegex(na.AlignmentError, "late failure"):
                na.NeedlemanWunsch(bin_dir=d).align("ACGT", "AGT")

    def test_input_iterator_error(self):
        # An error from the caller's own iterator is the caller's error,
        # not a complete batch
        def pairs():
            yield ("ACGT", "AGT")
            raise OSError("input source failed")
        with self.assertRaisesRegex(OSError, "input source failed"):
            list(na.NeedlemanWunsch().align_pairs(pairs()))


class SmithWatermanTest(unittest.TestCase):
    def test_hits(self):
        hits = na.SmithWaterman(max_hits=2).align("acgtacgtacgt",
                                                 "ttacgtacgtaa")
        self.assertEqual(len(hits), 2)
        h = hits[0]
        self.assertEqual((h.score, h.align_a, h.markers, h.align_b, h.pos_a,
                          h.len_a, h.pos_b, h.len_b),
                         (18, "acgtacgta", "|||||||||", "acgtacgta", 0, 9,
                          2, 9))

    def test_same_as_tool(self):
        pairs = random_pairs(40, seed=5)
        fasta = "".join(">a\n%s\n>b\n%s\n" % p for p in pairs)
        want = tool_output("smith_waterman", "--pretty", "--maxhits", "3",
                           "--minscore", "5", "--file", "-", stdin=fasta)
        got = []
        for i, hits in enumerate(na.SmithWaterman(
                max_hits=3, min_score=5).align_pairs(pairs)):
            a, b = pairs[i]
            got.append("== Alignment %d lengths (%d, %d):\n\n"
                       % (i, len(a), len(b)))
            for j, h in enumerate(hits):
                got.append("hit %d.%d score: %d\n  %s  [pos: %d; len: %d]\n"
                           "  %s\n  %s  [pos: %d; len: %d]\n\n"
                           % (i, j, h.score, h.align_a, h.pos_a, h.len_a,
                              h.markers, h.align_b, h.pos_b, h.len_b))
            got.append("==\n")
        self.assertEqual("".join(got), want)

    def test_empty_and_no_hits(self):
        got = list(na.SmithWaterman().align_pairs(
            [("", "ACGT"), ("AAAA", "CCCC"), ("acgtacgt", "acgtacgt")]))
        self.assertEqual(got[0], [])
        self.assertEqual(got[1], [])
        self.assertEqual(got[2][0].score, 16)

    def test_fast_local(self):
        # --fastlocal: the same best score for single-hit runs
        pairs = random_pairs(20, seed=7)
        plain = [h[0].score if h else None for h in
                 na.SmithWaterman(max_hits=1).align_pairs(pairs)]
        fast = [h[0].score if h else None for h in
                na.SmithWaterman(max_hits=1, fast_local=True).align_pairs(pairs)]
        self.assertEqual(fast, plain)

    def test_stream_backpressure(self):
        run_pipe_test(self._stream_backpressure)

    def _stream_backpressure(self):
        import itertools
        import time
        from unittest.mock import patch

        real = ("ACGT", "ACGT")
        empty = ("", "")
        tools = []
        popen = subprocess.Popen

        def start(*args, **kwargs):
            proc = popen(*args, **kwargs)
            tools.append(proc)
            return proc

        with patch.object(na.subprocess, "Popen", start):
            sw = na.SmithWaterman()
            batch = sw.align_pairs([real] + [empty] * 5000 + [real])
            self.assertFalse(tools)
            results = list(batch)
            self.assertEqual(len(results), 5002)
            self.assertTrue(results[0])
            self.assertEqual(results[0], results[-1])
            self.assertTrue(all(row == [] for row in results[1:-1]))
            self.assertIsNot(results[1], results[2])
            self.assertEqual(len(tools), 2)

            batch = sw.align_pairs(itertools.chain([real], itertools.repeat(empty)))
            try:
                self.assertEqual(next(batch), results[0])
            finally:
                batch.close()
            self.assertEqual(len(tools), 3)

            # A caller pausing at a yield must not force a process change.
            batch = sw.align_pairs([("ACGT" * 12, "ACGT" * 12), empty] * 2500)
            next(batch)
            time.sleep(0.3)
            self.assertEqual(len(list(batch)), 4999)
            self.assertEqual(len(tools), 4)

            # A tool reporting failure at EOF must prevent a replacement.
            def failing(*args, **kwargs):
                script = ("import sys; sys.stdin.read(); "
                          "print('== Alignment 0\\n\\n=='); "
                          "sys.exit('late failure')")
                return start([sys.executable, "-c", script], **kwargs)

            with patch.object(na.subprocess, "Popen", failing):
                with self.assertRaisesRegex(na.AlignmentError, "late failure"):
                    list(sw.align_pairs([real] + [empty] * 5000 + [real]))
            self.assertEqual(len(tools), 5)
            for proc in tools:
                self.assertIsNotNone(proc.poll())
                for stream in (proc.stdin, proc.stdout, proc.stderr):
                    self.assertTrue(stream.closed)

    def test_stop_early_stops_reading_input(self):
        # Pairs with an empty sequence never reach the tool; closing the
        # batch must still stop the reader of the caller's pairs
        import time
        pulled = [0]

        def endless():
            while True:
                pulled[0] += 1
                yield ("", "ACGT")
        it = na.SmithWaterman().align_pairs(endless())
        self.assertEqual(next(it), [])
        it.close()
        time.sleep(0.3)
        seen = pulled[0]
        time.sleep(0.3)
        self.assertEqual(pulled[0], seen)
        self.assertLess(seen, 100000)

    def test_score_pairs_large_threaded_and_open_pipe(self):
        # 5,000 pairs with threads=8 must stream over pipes without deadlocking
        seq = "ACGT" * 20
        pairs = [(seq, seq) for _ in range(5000)]
        nw = na.NeedlemanWunsch(threads=8)
        scores = list(nw.score_pairs(pairs))
        self.assertEqual(len(scores), 5000)
        self.assertTrue(all(s == len(seq) for s in scores))

        # Open pipe (--file -) must yield scores incrementally without waiting for EOF
        import os, subprocess, select, threading
        bin_path = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "bin", "needleman_wunsch"
        )
        proc = subprocess.Popen(
            [bin_path, "--scoreonly", "--threads", "8", "--file", "-"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, text=True,
        )
        try:
            # Write > 64 KiB on a background thread (exceeding zlib's 64 KiB
            # read buffer while staying far below the 2,048-pair batch chunk)
            # and keep stdin open without EOF.
            pseq = "ACGT" * 50
            def feed():
                for i in range(250):
                    proc.stdin.write(f">a{i}\n{pseq}\n>b{i}\n{pseq}\n")
                proc.stdin.flush()
            t = threading.Thread(target=feed, daemon=True)
            t.start()
            ready, _, _ = select.select([proc.stdout], [], [], 5.0)
            self.assertTrue(bool(ready), "open pipe --scoreonly blocked waiting for EOF")
            line = proc.stdout.readline()
            self.assertIn("score:", line)
            t.join(timeout=5.0)
        finally:
            proc.stdin.close()
            proc.stdout.read()
            proc.stdout.close()
            proc.stderr.close()
            proc.wait(timeout=5)
        self.assertEqual(proc.returncode, 0)


if __name__ == "__main__":
    unittest.main()
