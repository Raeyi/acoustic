"""Build the Windows runtime resource for the standalone mph2geo executable."""

import argparse
import ctypes
from ctypes import wintypes
import hashlib
from importlib import machinery, metadata
from io import BytesIO
import json
import os
from pathlib import Path
import platform
import struct
import sys
import sysconfig
import tempfile
import zipfile


MAGIC = b"MPHRUN1\n"
MAX_FILES = 50_000
MAX_FILE_BYTES = 256 * 1024 * 1024
MAX_TOTAL_BYTES = 512 * 1024 * 1024
ZIP_EPOCH = (1980, 1, 1, 0, 0, 0)
ROOT_FILES = ("python.exe", "python3.dll", "vcruntime140.dll", "vcruntime140_1.dll", "LICENSE.txt")
STDLIB_OMIT = {"test", "tests", "ensurepip", "idlelib", "site-packages", "tkinter", "turtledemo"}
DEPENDENCIES = {"MPh": "1.4.0", "JPype1": "1.7.1", "numpy": "2.5.4", "gmsh": "4.11.1"}


def source_files(root, omit=()):
    def walk_error(error):
        raise error

    for directory, children, names in os.walk(root, onerror=walk_error):
        children[:] = sorted(name for name in children if name not in omit and name != "__pycache__")
        for name in sorted(names):
            path = Path(directory) / name
            if path.suffix not in {".pyc", ".pyo"}:
                yield path, path.relative_to(root)


def stdlib_zip(root):
    output = BytesIO()
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for source, path in source_files(root, STDLIB_OMIT):
            entry = zipfile.ZipInfo(path.as_posix(), ZIP_EPOCH)
            archive.writestr(entry, source.read_bytes(), compress_type=zipfile.ZIP_DEFLATED)
    return output.getvalue()


def package_sources(roots):
    for name, version in DEPENDENCIES.items():
        for root in roots:
            matches = list(metadata.distributions(name=name, path=[str(root)]))
            if not matches:
                continue
            if len(matches) != 1 or matches[0].version != version:
                raise ValueError(f"Expected {name} {version} in {root}")
            # Preserve the wheel metadata and its licenses. MPh reads its
            # own Metadata-Version and Version at import time.
            directories = [path for path in root.glob("*.dist-info")
                           if path.name.lower() == f"{name}-{version}.dist-info".lower()]
            if len(directories) != 1:
                raise ValueError(f"Cannot locate {name} wheel metadata in {root}")
            yield name, root, directories[0]
            break
        else:
            raise ValueError(f"Install {name} {version} or provide its unpacked wheel using --modules")


def runtime_files(base, roots):
    yield from ((name, base / name) for name in ROOT_FILES)
    tag = f"python{sys.version_info.major}{sys.version_info.minor}"
    yield f"{tag}.dll", base / f"{tag}.dll"
    yield f"{tag}.zip", stdlib_zip(base / "Lib")
    # Do not consult the user site, registry Python paths, or PYTHONPATH.
    yield f"{tag}._pth", f"{tag}.zip\nDLLs\nLib\\site-packages\n".encode("ascii")
    for source, relative in source_files(base / "DLLs"):
        if not source.name.startswith(("_test", "_ctypes_test", "_tkinter", "tcl", "tk")):
            yield f"DLLs/{relative.as_posix()}", source

    site = "Lib/site-packages"
    package_roots = {"MPh": ("mph",), "JPype1": ("jpype", "org.jpype.jar"),
                     "numpy": ("numpy", "numpy.libs"), "gmsh": ("gmsh.py",)}
    for name, root, distribution in package_sources(roots):
        components = [distribution.name, *package_roots[name]]
        if name == "JPype1":
            extension = next(("_jpype" + suffix for suffix in machinery.EXTENSION_SUFFIXES
                              if (root / ("_jpype" + suffix)).is_file()), None)
            if extension is None:
                raise ValueError(f"Cannot locate a JPype extension for this Python ABI in {root}")
            components.append(extension)
        for component in components:
            path = root / component
            if path.is_dir():
                for source, relative in source_files(path):
                    yield f"{site}/{component}/{relative.as_posix()}", source
            else:
                yield f"{site}/{component}", path
        if name == "gmsh":
            dll = root / "gmsh-4.11.dll"
            license_file = root / "share" / "doc" / "gmsh" / "LICENSE.txt"
            if root == Path(sysconfig.get_path("platlib")).resolve():
                # pip installs the wheel's data paths under the environment
                # prefix. An offline pip --target tree puts them under root.
                data = Path(sysconfig.get_path("data"))
                if not dll.is_file():
                    dll = data / "Lib" / dll.name
                if not license_file.is_file():
                    license_file = data / license_file.relative_to(root)
            yield f"{site}/{dll.name}", dll
            yield "licenses/Gmsh-LICENSE.txt", license_file

    info = {"python": platform.python_version(), "packages": DEPENDENCIES}
    yield "runtime-manifest.json", (json.dumps(info, sort_keys=True, indent=2) + "\n").encode("ascii")


class XpressCompressor:
    def __init__(self):
        cabinet = ctypes.WinDLL("cabinet.dll", use_last_error=True, winmode=0x800)
        self.compress = cabinet.Compress
        self.compress.argtypes = [wintypes.HANDLE, ctypes.c_void_p, ctypes.c_size_t,
                                  ctypes.c_void_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_size_t)]
        self.compress.restype = wintypes.BOOL
        self.close = cabinet.CloseCompressor
        self.close.argtypes = [wintypes.HANDLE]
        self.close.restype = wintypes.BOOL
        create = cabinet.CreateCompressor
        create.argtypes = [wintypes.DWORD, ctypes.c_void_p, ctypes.POINTER(wintypes.HANDLE)]
        create.restype = wintypes.BOOL
        self.handle = wintypes.HANDLE()
        if not create(4, None, ctypes.byref(self.handle)):  # COMPRESS_ALGORITHM_XPRESS_HUFF
            raise ctypes.WinError(ctypes.get_last_error())

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close(self.handle)

    def encode(self, data):
        if not data:
            return data
        # Store incompressible data as-is. A buffer no larger than the input
        # avoids allocation for an output we would discard anyway.
        buffer = ctypes.create_string_buffer(len(data))
        size = ctypes.c_size_t()
        if not self.compress(self.handle, data, len(data), buffer, len(data), ctypes.byref(size)):
            error = ctypes.get_last_error()
            if error != 122:  # ERROR_INSUFFICIENT_BUFFER
                raise ctypes.WinError(error)
            return data
        return buffer.raw[:size.value] if size.value < len(data) else data


def write_payload(output, files):
    files = sorted(files)
    if not files or len(files) > MAX_FILES or len({path.lower() for path, _ in files}) != len(files):
        raise ValueError("Runtime payload has too many entries, duplicate paths, or no files")
    total = 0
    with XpressCompressor() as compression:
        output.write(MAGIC)
        output.write(struct.pack("<I", len(files)))
        for path, source in files:
            name = path.encode("ascii")
            parts = path.split("/")
            if (len(name) > 240 or any(not part or part[-1] in " ." for part in parts)
                    or any(ord(char) < 32 or ord(char) > 126 or char in '<>:"\\|?*' for char in path)):
                raise ValueError(f"Invalid runtime payload path: {path}")
            data = source.read_bytes() if isinstance(source, Path) else source
            total += len(data)
            if len(data) > MAX_FILE_BYTES or total > MAX_TOTAL_BYTES:
                raise ValueError("Runtime payload exceeds its extraction budget")
            stored = compression.encode(data)
            output.write(struct.pack("<HII", len(name), len(stored), len(data)))
            output.write(name)
            output.write(stored)
    return len(files), total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="Destination resource payload")
    parser.add_argument("--modules", action="append", default=[], type=Path,
                        help="Unpacked wheel root, searched before this interpreter's site-packages")
    args = parser.parse_args()
    if (sys.platform != "win32" or platform.python_implementation() != "CPython"
            or platform.machine().lower() != "amd64" or sys.maxsize < 2**32
            or sys.version_info < (3, 12)):
        parser.error("Invoke the builder with Windows x64 CPython 3.12 or newer")
    roots = [path.resolve(strict=True) for path in args.modules]
    roots.append(Path(sysconfig.get_path("platlib")).resolve())
    output = args.output.resolve()
    temp = None
    try:
        with tempfile.NamedTemporaryFile(dir=output.parent, delete=False) as stream:
            temp = Path(stream.name)
            count, total = write_payload(stream, runtime_files(Path(sys.base_prefix), roots))
        os.replace(temp, output)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
    with output.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    print(f"{count} runtime files, {total} bytes unpacked, {output.stat().st_size} bytes packed, SHA-256 {digest}")


if __name__ == "__main__":
    main()
