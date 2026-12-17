"""Configure regression: explicit package paths survive configuration (issue #165).

Run in the COCOA runtime (source setup_cvmfs.sh): python COCOA/tests/test_cmake_package_paths.py
Requires cmake and the environment variables GEANT4_DIR, ROOT_DIR and TBB_DIR of
the setup script. Only the configure step runs. Retains artifacts in a
temporary directory.

Second copies of the Geant4, ROOT and TBB installations are made available
under other paths (symbolic links to the install prefixes), so a different but
valid location can be requested. Then:
- environment only: Geant4_DIR, ROOT_DIR and TBB_DIR come from the environment;
- explicit: -D values pointing at the copies are kept although the environment
  points elsewhere, also on a second configure of the same build directory.
  Before the fix the cache loops deleted them and the environment won;
- refresh: a value taken from the environment follows the environment when it
  changes in an existing build directory, with a warning to reconfigure with
  --fresh.
"""

import os
from pathlib import Path
import re
import subprocess
import tempfile

PACKAGES = {  # cache variable: (environment variable, depth of the package directory below the prefix)
    "Geant4_DIR": ("GEANT4_DIR", 3),   # <prefix>/lib64/cmake/Geant4
    "ROOT_DIR": ("ROOT_DIR", 1),       # <ROOTSYS>/cmake
    "TBB_DIR": ("TBB_DIR", 3),         # <prefix>/lib64/cmake/TBB
}


def cache(build):
    text = (build / "CMakeCache.txt").read_text()
    return {var: re.search(rf"^{var}:\w+=(.*)$", text, re.M).group(1) for var in PACKAGES}


def configure(source, build, env, *definitions):
    build.mkdir(exist_ok=True)
    command = ["cmake", "-S", str(source), "-B", str(build)] + [f"-D{d}" for d in definitions]
    result = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                            timeout=900)
    log = build / f"configure{len(list(build.glob('configure*.log')))}.log"
    log.write_text(result.stdout)
    assert result.returncode == 0, f"configure failed; see {log}"
    return result.stdout


def main():
    cocoa = Path(__file__).resolve().parents[1]
    output = Path(tempfile.mkdtemp(prefix="cocoa-cmake-paths-"))
    print(f"Artifacts: {output}", flush=True)
    real, alternative = {}, {}
    for var, (env_var, depth) in PACKAGES.items():
        directory = Path(os.environ[env_var])
        assert directory.is_dir(), f"{env_var}={directory} is not a directory"
        prefix = directory.parents[depth - 1]
        link = output / f"copy_{var}"
        link.symlink_to(prefix, target_is_directory=True)
        real[var] = str(directory)
        alternative[var] = str(link / directory.relative_to(prefix))
    env = dict(os.environ)
    alt_env = dict(env, **{env_var: alternative[var] for var, (env_var, _) in PACKAGES.items()})

    configure(cocoa, output / "env_only", env)
    assert cache(output / "env_only") == real, cache(output / "env_only")
    print("PASS environment only: Geant4_DIR, ROOT_DIR and TBB_DIR taken from the environment", flush=True)

    explicit = [f"{var}={path}" for var, path in alternative.items()]
    text = configure(cocoa, output / "explicit", env, *explicit)
    assert cache(output / "explicit") == alternative, cache(output / "explicit")
    for var in PACKAGES:
        assert f"COCOA: keeping {var}={alternative[var]}" in text, var
    configure(cocoa, output / "explicit", env)
    assert cache(output / "explicit") == alternative, cache(output / "explicit")
    print("PASS explicit: -D paths kept against the environment, also on reconfigure", flush=True)

    configure(cocoa, output / "refresh", alt_env)
    assert cache(output / "refresh") == alternative, cache(output / "refresh")
    text = configure(cocoa, output / "refresh", env)
    assert cache(output / "refresh") == real, cache(output / "refresh")
    assert "follows the environment" in text and "--fresh" in text, "no warning about the changed location"
    print("PASS refresh: a location taken from the environment follows it, with a warning", flush=True)
    print("PASS: CMake package paths", flush=True)


if __name__ == "__main__":
    main()
