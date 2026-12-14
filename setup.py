from setuptools import setup, Extension
from Cython.Distutils import build_ext

import numpy as np
import os
import subprocess as sbp
import sys
import shlex
import tempfile

def binaries_directory():
    path = "."

    if '--target' in sys.argv:
      path = os.path.abspath(sys.argv[sys.argv.index('--target')+1])

    if 'editable_wheel' in sys.argv:
      path = os.path.dirname(os.path.abspath(__file__))

    if path == ".":
      print('no installation path found', file=sys.stderr)
    return path

bin_dir = binaries_directory()
print("BIN_DIR",bin_dir)

# Get the root folder of the CLASS installation -- this setup.py should be in that folder
root_folder = os.path.dirname(os.path.abspath(__file__))

# Recover the compiler
cc_cmd = shlex.split(os.environ.get("CC", "cc"))

# Check if there is a gcc (or other compiler that supports this option)
# that we can explicitly include during compilation
def get_compiler_lib_dir(cmd):
    try:
        res = sbp.run(
            cmd + ["-print-libgcc-file-name"],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            return os.path.normpath(os.path.dirname(res.stdout.strip()))
    except OSError:
        pass
    return None
# Try to see if we can/need to use mvec/m
def supports_mvec(cmd):
    # Test linking a minimal program with -lmvec and -lm
    code = "int main(void) { return 0; }\n"
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            src_path = os.path.join(tmpdir, "probe.c")
            out_path = os.path.join(tmpdir, "probe.out")
            with open(src_path, "w", encoding="utf-8") as f:
                f.write(code)
            res = sbp.run(
                cmd + [src_path, "-lmvec", "-lm", "-o", out_path],
                capture_output=True,
                text=True,
                check=False,
            )
            return res.returncode == 0
    except OSError:
        return False

# Now check what actually needs to be added:
library_dirs = [root_folder]
compiler_lib_dir = get_compiler_lib_dir(cc_cmd)
if compiler_lib_dir and (compiler_lib_dir not in library_dirs):
  library_dirs.append(compiler_lib_dir)

liblist = ["class"]
if supports_mvec(cc_cmd):
  liblist += ["mvec", "m"]

# define absolute paths
include_folder = os.path.join(root_folder, "include")
hiclassy_folder = os.path.join(root_folder, "python")
heat_folder = os.path.join(os.path.join(root_folder, "external"),"heating")
recfast_folder = os.path.join(os.path.join(root_folder, "external"),"RecfastCLASS")
hyrec_folder = os.path.join(os.path.join(root_folder, "external"),"HyRec2020")
hiclass_folder = os.path.join(os.path.join(root_folder, "gravity_smg"), "include")

# Keep the package version in sync with the C/Python runtime version.
with open(os.path.join(include_folder, 'common.h'), 'r') as v_file:
    version_defines = {
        fields[1]: fields[2].strip('"')
        for line in v_file
        if len(fields := line.split()) == 3 and fields[0] == '#define'
    }
VERSION = (version_defines['_VERSION_'].removeprefix('v') + '.'
           + version_defines['_HI_CLASS_REVISION_'])

# Define cython extension and fix Python version
hiclassy_ext = Extension("hiclassy._hiclassy", [os.path.join("python", "hiclassy.pyx")],
                       include_dirs=[np.get_include(), include_folder, heat_folder, recfast_folder, hyrec_folder, hiclass_folder],
                       libraries=liblist,
                       library_dirs=library_dirs,
                       language="c++",
                       extra_compile_args=["-std=c++11"],
                       depends=["libclass.a","python/chiclassy.pxd"]
                       )

hiclassy_ext.cython_directives = {'language_level': "3" if sys.version_info.major>=3 else "2"}




# 2. Check what files to include
def package_files(directory):
    paths = []
    direcs = []
    wanted_paths = {os.path.join(directory, d) for d in ["tools", "source", "main", "python", "include", "gravity_smg", "gravity_smg/include"]}
    for (path, directories, filenames) in os.walk(directory):
        # Only include those directories that we actually want
        if (path in wanted_paths or
            (path.startswith(os.path.join(directory,"external")) and not 'RealSpaceInterface' in path)):
          print("INCLUDING", path, filenames)
          for filename in filenames:
              paths.append(os.path.join(path, filename))
    return paths

pck_files = package_files(".")
pck_files.append("./Makefile")
# Debug print (only occurs when executed with the -v option)
print("Included files : ", pck_files)


# Make a custom builder in order to compile the C code as well, using the makefile
class hiclassy_builder(build_ext):

    def build_extension(self, ext):
      # Make sure to put the current python version into the 'PYTHON' variable
      env = os.environ.copy()
      if not 'PYTHON' in env:
        env['PYTHON'] = sys.executable

      # We need to put the actual files somewhere (e.g. the BBN file -- the easiest is just to copy the full class folder (although in the future we could imagine just copying the necessary files)

      # 1. Check where to install class to
      print("Running installation with arguments = ",sys.argv)
      path_install = binaries_directory()
      print("Selected corresponding installation path : ", path_install)

      env['CLASSDIR'] = path_install

      # Compile the C code only
      returncode = sbp.call(["make","libclass.a","-j"], env=env)
      if returncode!=0:
        raise RuntimeError("Unknown error occurred -- the Makefile compilation of class failed (return code %i). Run the installation with '-v' and check why this is the case from the makefile command output"%returncode)
      super().build_extension(ext)

# Finally, perform the actual setup
setup(
    name='hiclassy',
    version=VERSION,
    description='Python interface to the Cosmological Boltzmann code CLASS',
    url='http://www.class-code.net',
    cmdclass={'build_ext': hiclassy_builder},
    ext_modules=[hiclassy_ext],
    packages = ["hiclassy"],
    package_dir={"hiclassy":"."},
    package_data={'hiclassy': pck_files},
    include_package_data=True,
    zip_safe=False
)
