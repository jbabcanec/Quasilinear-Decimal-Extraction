"""Extract the unchanged one-digit arithmetic of PiDayMIDISequencer."""
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
upstream = HERE / "upstream/PiDayMIDISequencer.ino"
source = upstream.read_text(encoding="utf-8")
notice = source[:source.index("#include <MIDI.h>")]
core = source[source.index("/*\n * Code taken from a discussion on StackOverflow"):]
prefix = '''// Desktop adaptation: peripherals removed; calcPi arithmetic unchanged.\n#include <cstdio>\n#include <cstdlib>\n#include <cerrno>\n#include <chrono>\n'''
suffix = r'''
int main(int argc, char** argv) {
  if (argc != 2) { fprintf(stderr, "usage: diy_bellard POSITION\n"); return 2; }
  char* end = nullptr;
  errno = 0;
  long position = strtol(argv[1], &end, 10);
  if (errno || *end || position < 1 || position > 10000000) return 2;
  auto start = std::chrono::steady_clock::now();
  int digit = calcPi((int)position);
  double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  printf("%d\n", digit);
  fprintf(stderr, "{\"kernel_seconds\":%.9f,\"width\":1,\"position\":%ld}\n", seconds, position);
  return 0;
}
'''
adapter = HERE / "desktop.cpp"
adapter.write_text(notice + prefix + core + suffix, encoding="utf-8", newline="\n")
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
provenance = {
    "identity": "diyelectromusic PiDayMIDISequencer Bellard port, desktop adaptation",
    "retrieval_date": "2026-10-25",
    "repository": "https://github.com/diyelectromusic/sdemp",
    "commit": "dec9087c4755c5cb6523d8a114bd014654d3ff51",
    "source_url": "https://raw.githubusercontent.com/diyelectromusic/sdemp/dec9087c4755c5cb6523d8a114bd014654d3ff51/src/SDEMP/PiDayMIDISequencer/PiDayMIDISequencer.ino",
    "files": {str(p.relative_to(HERE)): sha(p) for p in [upstream, HERE / "upstream/LICENSE", adapter, Path(__file__)]},
    "license": "MIT; copyright notice retained in desktop.cpp and upstream/LICENSE",
    "adaptation": [
        "Remove Arduino peripherals, setup and sequential display scheduling; copy calcPi and all arithmetic support routines verbatim after newline normalization.",
        "Add one-shot CLI and nonintrusive steady-clock timing; no algorithmic changes.",
        "Use desktop 32-bit int and IEEE binary64 double, matching the mathematical source comments; no AVR emulation.",
        "Retain original fmod modular multiplication and original one-digit return (sum*10.0)."
    ],
    "compiler_flags": ["-O3", "-march=native", "-fwrapv", "-ffp-contract=off", "-std=c++17"],
    "position_convention": "CLI one-based decimal position N, passed unchanged to calcPi.",
    "output": "One digit on stdout; JSON kernel_seconds,width,position on stderr.",
    "category": "Direct decimal extraction, single thread, no prior digit inputs or prefix computation."
}
(HERE / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"adapter": str(adapter), "sha256": sha(adapter)}))
