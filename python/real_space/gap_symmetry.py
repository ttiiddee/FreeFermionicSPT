"""Start GAP for a Python symmetry request using the bundled algebra exporter."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


# Templates, trusted GAP source and definition paths arrive on stdin. The
# package path is passed separately so GAP can load it before reading the request.
_GAP_EXPORT = r'''
SetPackagePath("freefermionicSPT", GAPInfo.SystemEnvironment.FFSPT_PYTHON_PACKAGE);;
if LoadPackage("freefermionicSPT") <> true then
    Error("Cannot load freefermionicSPT and its GAP dependencies");
fi;
(function()
    local request, stream, definition, value, algebra, check;
    request := JsonStringToGap(ReadLine(InputTextUser()));
    if IsBound(request.template) then
        algebra := TwistedGroupCliffordAlgebra(BuildSymmetryInfo(request.template));
    else
        if IsBound(request.source) then
            stream := InputTextString(request.source);
            definition := ReadAsFunction(stream);
            CloseStream(stream);
        else
            definition := ReadAsFunction(request.file);
        fi;
        if definition = fail then Error("Cannot read the GAP symmetry definition"); fi;
        value := definition();
        if IsTwistedGroupCliffordAlgebra(value) then
            algebra := value;
        elif IsRecord(value) then
            check := ValidateSymmetryInfo(value);
            if not check.valid then Error(JoinStringsWithSeparator(check.errors, "; ")); fi;
            algebra := TwistedGroupCliffordAlgebra(value);
        else
            Error("The GAP definition must return a symmetry info record or a symmetry algebra");
        fi;
    fi;
    WriteAll(OutputTextUser(), Concatenation("\nFFSPT-SYMMETRY-DATA\n",
        FFSPTRSJSON(FFSPTRSExportData(algebra)), "\n"));
end)();
QUIT_GAP(0);
'''


def symmetry_data(request, gap=None):
    """Run the exact GAP exporter and return its decoded record."""
    executable = (shutil.which(os.fspath(gap)) if gap is not None else
                  shutil.which("gap", path=str(Path(sys.executable).parent)) or shutil.which("gap"))
    if executable is None:
        raise FileNotFoundError(f"GAP executable {gap or 'gap'!r} was not found; "
                                "set gap=... in Python or --gap on the command line")
    package = Path(__file__).resolve().parents[2]
    args = [executable, "-q", "-b", "--quitonbreak"]
    if package.parent.name.lower() == "pkg":
        args += ["-l", str(package.parent.parent) + ";"]
    args += ["-c", _GAP_EXPORT]
    env = os.environ.copy()
    env["FFSPT_PYTHON_PACKAGE"] = str(package)
    env["PATH"] = os.pathsep.join((str(Path(executable).absolute().parent), env.get("PATH", "")))
    process = subprocess.run(args, input=json.dumps(request, allow_nan=False) + "\n",
                             capture_output=True, text=True, encoding="utf-8", env=env)
    log, start, payload = process.stdout.rpartition("\nFFSPT-SYMMETRY-DATA\n")
    if process.returncode or not start:
        details = ((log if start else process.stdout) + "\n" + process.stderr).strip()
        raise ValueError("GAP could not construct the symmetry data: " +
                         (details[-2500:] or f"exit code {process.returncode}"))
    return json.loads(payload)
