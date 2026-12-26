"""Write the compilation database for the selected Make configuration."""
import json
from pathlib import Path
import shlex
import sys

cc, cxx, cflags, cxxflags, lib, cli = map(shlex.split, sys.argv[1:7])
entries = []
for name in sys.argv[7:]:
    path = Path(name)
    args = cxx + cxxflags if path.suffix == ".cpp" else cc + cflags
    if name.startswith("src/cli/"):
        args += cli
    elif name.startswith("examples/") or name == "tests/test_v2_api.c":
        args += ["-I", "include"]
    else:
        args += lib
    if name.startswith("src/"):
        args += ["-fPIC"]
    entries.append(dict(directory=str(Path.cwd()), file=name, arguments=args + ["-c", name]))
Path("build/compile_commands.json").write_text(json.dumps(entries, indent=2) + "\n")
