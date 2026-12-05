import re
import sys
from pathlib import Path


CUDA_LAUNCH = re.compile(
    rb"(?<![\w.:>])([A-Za-z_]\w*)\s*<<<\s*([^,<>\r\n]+?)\s*,\s*([^,<>\r\n]+?)\s*>>>\s*\((?!\s*\))"
)
CXX_SUFFIXES = {".c", ".cc", ".cpp", ".cu", ".cuh", ".h", ".hpp"}


def translate_launches(source, code):
    translated = CUDA_LAUNCH.sub(rb"numagsans_cpu::launch(\1, \2, \3, ", code)
    remaining = translated.find(b"<<<")
    if remaining != -1:
        line = translated.count(b"\n", 0, remaining) + 1
        raise ValueError(f"{source}:{line}: unsupported CUDA kernel launch. Expected kernel<<<blocks, threads>>>(args).")
    return translated


def generate(source_dir, output_dir, source_list):
    source_dir = source_dir.resolve()
    output_dir = output_dir.resolve()
    if source_dir == output_dir or source_dir in output_dir.parents or output_dir in source_dir.parents:
        raise ValueError("The generated CPU sources must be in a separate directory from the original sources.")

    copies = {}
    for path in source_list.read_text(encoding="utf-8").splitlines():
        source = Path(path)
        relative = source.relative_to(source_dir)
        code = source.read_bytes()
        if source.suffix in CXX_SUFFIXES:
            code = translate_launches(source, code)
        if relative == Path("NuMagSANS.cu"):
            relative = Path("NuMagSANS_CPU.cpp")
        copies[relative] = code

    manifest = output_dir / ".generated-files"
    if manifest.is_file():
        previous = {Path(path) for path in manifest.read_text(encoding="utf-8").splitlines()}
        for relative in previous - copies.keys():
            path = (output_dir / relative).resolve()
            if output_dir in path.parents and path.is_file():
                path.unlink()

    for relative, code in copies.items():
        destination = output_dir / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(code)

    manifest.write_text("".join(f"{relative.as_posix()}\n" for relative in sorted(copies)), encoding="utf-8")


if __name__ == "__main__":
    try:
        generate(*(Path(argument) for argument in sys.argv[1:]))
    except (OSError, ValueError) as error:
        sys.exit(str(error))
