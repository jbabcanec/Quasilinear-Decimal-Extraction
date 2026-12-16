"""Record the unchanged Racket source, wrapper and prepared local runtime."""
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
runtime = ROOT / "tmp/remaining_extractors/other/racket"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
paths = [HERE / "upstream/main.rkt", HERE / "upstream/info.rkt", HERE / "upstream/LICENSE", HERE / "cli.rkt", Path(__file__)]
compiled = list(HERE.rglob("*.zo")) + list(HERE.rglob("*.dep"))
provenance = {
    "identity": "logc/pidec Typed Racket implementation of Bellard decimal extraction",
    "retrieval_date": "2026-10-25",
    "repository": "https://github.com/logc/pidec",
    "commit": "4ec0b094709d83d54cb1de69209ecfd6a642573d",
    "source_url": "https://raw.githubusercontent.com/logc/pidec/4ec0b094709d83d54cb1de69209ecfd6a642573d/main.rkt",
    "files": {str(p.relative_to(HERE)): sha(p) for p in paths},
    "compiled_before_timing": {str(p.relative_to(HERE)): sha(p) for p in compiled},
    "license": "MIT, retained verbatim in upstream/LICENSE",
    "adaptation": "No changes to main.rkt. cli.rkt calls its exported main function once, pads output to nine digits, and emits timing JSON.",
    "position_convention": "One-based decimal position N passed unchanged to main.",
    "runtime": {
        "identity": "Official Racket v9.0 [cs], Windows x86_64 portable minimal distribution",
        "url": "https://download.racket-lang.org/releases/9.0/installers/racket-minimal-9.0-x86_64-win32-cs.tgz",
        "published_sha256": "027b26a77631210ffd3341220e07613dee64a846ce4b320c8e2a32237face56d",
        "archive_sha256": sha(runtime.parent / "racket-minimal-9.0-x86_64-win32-cs.tgz"),
        "executable": str((runtime / "Racket.exe").relative_to(ROOT)),
        "executable_sha256": sha(runtime / "Racket.exe"),
        "package_database": (runtime / "share/pkgs/pkgs.rktd").read_text(encoding="utf-8"),
        "environment": {"PLTUSERHOME": "absolute path to tmp/remaining_extractors/other"},
        "prepare_commands": [
            "raco pkg install --installation --auto --binary --no-docs --jobs 1 math-lib typed-racket-lib",
            "raco pkg install --installation --deps force --no-setup --no-docs while-loop",
            "Racket.exe -l racket/base -l compiler/cm -e '(managed-compile-zo \"validation/baselines/racket_pidec/cli.rkt\")'"
        ],
        "while_loop": "Pinned catalog commit 69e33eef851c8db79536dcdb86bbfe113f7dcdda from jbclements/while-loop; main module inspected before use. Its optional documentation dependencies were not installed; the imported module uses base only.",
        "sandbox_note": "The official runtime failed loading under the restricted Windows sandbox with Illegal System DLL Relocation; elevated tool execution loads normally."
    },
    "benchmark_command": ["tmp/remaining_extractors/other/racket/Racket.exe", "validation/baselines/racket_pidec/cli.rkt", "POSITION"],
    "output": "Nine decimal digits on stdout; JSON kernel_seconds,width,position on stderr. Verify all nine; source's floating accumulation may lose accuracy at larger positions.",
    "category": "Direct decimal extraction; source uses prime-by-prime modular recurrence, no prior pi digits or full-prefix approximation, no parallelism."
}
(HERE / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"source_sha256": sha(HERE / "upstream/main.rkt"), "compiled_files": len(compiled)}))
