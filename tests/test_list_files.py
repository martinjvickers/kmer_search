"""Compile and exercise every production createFileList wrapper without KMC."""
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class ListFileTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scratch = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.scratch.cleanup)
        cls.directory = Path(cls.scratch.name)
        cls.readers = {}
        for source in sorted(ROOT.glob("*.cpp")):
            match = re.search(
                r"vector<(CharString|string)> createFileList\([^)]*\)\n\{[\s\S]*?\n\}",
                source.read_text(),
            )
            if not match:
                continue
            # CharString conversion is isolated here; the production wrapper
            # and shared parser are compiled verbatim, not reimplemented.
            harness = """
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include "list_file.h"
using namespace std;
using CharString = std::string;
const char *toCString(const CharString &value) { return value.c_str(); }
""" + match.group(0) + """
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    for (const auto &entry : createFileList(argv[1]))
        cout << entry << '\\n';
}
"""
            harness_path = cls.directory / (source.stem + ".cpp")
            harness_path.write_text(harness)
            executable = cls.directory / source.stem
            subprocess.run(
                [os.environ.get("CXX", "g++"), "-std=c++14",
                 "-Wall", "-Wextra", "-Werror", "-I", str(ROOT),
                 str(harness_path), "-o", str(executable)],
                check=True, capture_output=True, text=True,
            )
            cls.readers[source.name] = executable
        if len(cls.readers) != 10:
            raise AssertionError("Expected all ten production list readers")

    def check_list(self, content, expected):
        fixture = self.directory / "list.txt"
        fixture.write_bytes(content)
        for name, executable in self.readers.items():
            with self.subTest(reader=name):
                result = subprocess.run(
                    [str(executable), str(fixture)], check=True,
                    capture_output=True, text=True, timeout=5,
                )
                self.assertEqual(result.stdout.splitlines(), expected)

    def test_plain_entries_preserve_order_and_duplicates(self):
        self.check_list(b"stripe2.bin\nstripe1.bin\nstripe2.bin\n",
                        ["stripe2.bin", "stripe1.bin", "stripe2.bin"])

    def test_blank_lines_and_trailing_whitespace(self):
        self.check_list(b"\n \t\n  stripe1.bin \t\n\nstripe2.bin\t \n\n",
                        ["stripe1.bin", "stripe2.bin"])

    def test_trailing_text_and_comments(self):
        self.check_list(b"# matrices\n  # ignored\nstripe1.bin notes here\n"
                        b"stripe2.bin\t# another stripe\n",
                        ["stripe1.bin", "stripe2.bin"])

    def test_crlf_and_last_line_without_newline(self):
        self.check_list(b"\r\n\tstripe1.bin\r\n \t\r\nstripe2.bin",
                        ["stripe1.bin", "stripe2.bin"])

    def test_accession_count_and_positions(self):
        # 64 valid accessions must remain one stripe, despite blank lines.
        entries = ["acc" + str(i) for i in range(64)]
        content = ("\n\n".join(e + "\tannotation" for e in entries)
                   + "\n \t\n").encode()
        self.check_list(content, entries)

    def test_empty_and_comment_only_files(self):
        self.check_list(b"", [])
        self.check_list(b"\n \t\r\n# nothing\n", [])


if __name__ == "__main__":
    unittest.main()
