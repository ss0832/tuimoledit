# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 ss0832
"""Run the tuimoledit terminal editor from Python."""

import os
import shutil
import subprocess
import sysconfig

__all__ = ["find_binary", "run"]


def find_binary():
    """Return the path of the tuimoledit executable installed with this package."""
    exe = "tuimoledit" + (sysconfig.get_config_var("EXE") or "")
    user_scheme = "nt_user" if os.name == "nt" else "posix_user"
    for directory in (
        sysconfig.get_path("scripts"),
        sysconfig.get_path("scripts", user_scheme),
    ):
        path = os.path.join(directory, exe)
        if os.path.isfile(path):
            return path
    path = shutil.which(exe)
    if path is None:
        raise FileNotFoundError("the tuimoledit executable was not found")
    return path


def run(args=()):
    """Open the editor with command-line arguments; return its exit status.

    Example: ``tuimoledit.run(["molecule.xyz", "-o", "out.xyz"])``
    """
    return subprocess.call([find_binary(), *map(os.fspath, args)])
