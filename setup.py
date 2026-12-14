from setuptools import setup, Extension
from setuptools.command.build_py import build_py
from Cython.Distutils import build_ext

import glob
import numpy as np
import os
import shutil
import subprocess as sbp
import sys
import shlex
import tempfile

# ---- choose the wrapper to build: keep exactly one line uncommented ----
WRAPPER = "new"     # auto-generated wrapper: python/hiclassy/hiclassy_auto.pyx + new hand-written wrapper python/hiclassy/hiclassy.py
#WRAPPER = "old"    # old hand-written wrapper:  python/hiclassy.pyx

# Within setuptools, build_py copies a file into ./build/lib.*/hiclassy/ only if its
# source is newer than the copy already there. Thus, simply switching WRAPPER
# without clearing a previous build would mix up versions and create problems.
# The following lines remove the directories of setuptools (build/lib.*, build/temp.*,
# build/bdist.*). They keep the object files that the Makefile writes in build/, so that
# 'make libclass.a' only recompiles what changed, except input.o: it contains the path
# __CLASSDIR__ (see CLASSDIR below), which is not the same for the two wrappers.
_build_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build")
for _path in glob.glob(os.path.join(_build_dir, "lib.*")) + glob.glob(os.path.join(_build_dir, "temp.*")) + glob.glob(os.path.join(_build_dir, "bdist.*")):
    shutil.rmtree(_path, ignore_errors=True)
if os.path.exists(os.path.join(_build_dir, "input.o")):
    os.remove(os.path.join(_build_dir, "input.o"))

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

def generate_new_wrapper():
    # The "new" wrapper's Cython sources (python/hiclassy/chiclassy_auto.pxd,
    # python/hiclassy/hiclassy_auto.pyx) are auto-generated from the C headers by
    # generate_main.py. 'pip install .' always compiles the extension against a
    # freshly (re)generated wrapper.
    generator = os.path.join(root_folder, "python", "hiclassy_auto_gen", "generator", "generate_main.py")
    # check_call aborts the install if generation fails.
    sbp.check_call([sys.executable, generator])

# Comment the next two lines if you want to skip the regeneration of the wrapper's Cython
# sources and re-use the previous existing ones
if WRAPPER == "new":
    generate_new_wrapper()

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
hiclass_folder = os.path.join(root_folder, "gravity_smg", "include")
hmcode_folder = os.path.join(root_folder, "external", "HMcode")
halofit_folder = os.path.join(root_folder, "external", "Halofit")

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
if WRAPPER == "old":
    hiclassy_ext = Extension("hiclassy._hiclassy", [os.path.join("python", "hiclassy.pyx")],
                           include_dirs=[np.get_include(), include_folder, heat_folder, recfast_folder, hyrec_folder, hiclass_folder],
                           libraries=liblist,
                           library_dirs=library_dirs,
                           language="c++",
                           extra_compile_args=["-std=c++11"],
                           depends=["libclass.a","python/chiclassy.pxd"]
                           )
elif WRAPPER == "new":
    hiclassy_ext = Extension("hiclassy.hiclassy_auto", [os.path.join("python", "hiclassy", "hiclassy_auto.pyx")],
                           include_dirs=[np.get_include(), include_folder, heat_folder, recfast_folder, hyrec_folder, hiclass_folder, hmcode_folder, halofit_folder,
                                         os.path.join(root_folder, "python", "hiclassy")],
                           libraries=liblist,
                           library_dirs=library_dirs,
                           language="c++",
                           extra_compile_args=["-std=c++11"],
                           depends=["libclass.a","python/hiclassy/chiclassy_auto.pxd"]
                           )
else:
    raise ValueError("WRAPPER must be either 'old' or 'new', got %r" % WRAPPER)

hiclassy_ext.cython_directives = {'language_level': "3" if sys.version_info.major>=3 else "2"}




# 2. Check what files to include (only needed for the old wrapper, which is
# installed by copying the whole repository into the 'hiclassy' package)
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
              # Explicit package data can bypass the exclusions in MANIFEST.in.
              if filename in ("hiclassy.cpp", "hiclassy.c"):
                  continue
              if filename.endswith((".o", ".opp", ".a", ".so", ".dylib", ".dll",
                                    ".pyc", ".pyo", ".pyd", ".gch")):
                  continue
              paths.append(os.path.join(path, filename))
    return paths

if WRAPPER == "old":
    pck_files = package_files(".")
    pck_files.append("./Makefile")
    # Debug print (only occurs when executed with the -v option)
    print("Included files : ", pck_files)
else:
    pck_files = []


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

      if WRAPPER == "old":
        # the old wrapper sets CLASS's base_path itself, at runtime, to the
        # installed package directory (see HiClass.__cinit__ in hiclassy.pyx):
        # the CLASSDIR compiled in here is only a fallback.
        env['CLASSDIR'] = path_install
      else:
        # the new wrapper also sets CLASS's base_path itself, at runtime, to the
        # installed package directory (see HiClass_auto.__cinit__ in
        # hiclassy_auto_gen/generator/hiclassy_basics.pyx) whenever the hiclassy/external/
        # data files declared below as package_data were actually bundled with the
        # install. The CLASSDIR compiled in here (the source tree) is only a
        # fallback, used e.g. in a development checkout without that bundled data.
        env['CLASSDIR'] = root_folder

      # Compile the C code only
      returncode = sbp.call(["make","libclass.a","-j"], env=env)
      if returncode!=0:
        raise RuntimeError("Unknown error occurred -- the Makefile compilation of class failed (return code %i). Run the installation with '-v' and check why this is the case from the makefile command output"%returncode)
      super().build_extension(ext)

# Only used for WRAPPER == "new": the data files CLASS reads at runtime (sBBN, HyRec,
# heating, distortions) live under the repository's "external/" directory, outside the
# "python/hiclassy" package directory. We copy those *.dat files, and the python script
# that distortions.c runs to compute the files of a new detector
# (distortions/generate_PCA_files.py), into
# build_lib/hiclassy/external/... after the normal build_py step, landing them at
# <site-packages>/hiclassy/external/... -- right where HiClass_auto.__cinit__'s base_path
# (see hiclassy_auto_gen/generator/hiclassy_basics.pyx) expects to find them, making the
# installed package relocatable instead of depending on the build-time source tree
# (see the CLASSDIR comment above).
EXTERNAL_DATA_SUBDIRS = ["bbn", "distortions", "heating", "HyRec2020"]

class hiclassy_build_py(build_py):
    def run(self):
        super().run()
        if WRAPPER != "new":
            return
        dest_root = os.path.join(self.build_lib, "hiclassy", "external")
        for sub in EXTERNAL_DATA_SUBDIRS:
            src_dir = os.path.join(root_folder, "external", sub)
            dst_dir = os.path.join(dest_root, sub)
            os.makedirs(dst_dir, exist_ok=True)
            for f in glob.glob(os.path.join(src_dir, "*.dat")) + glob.glob(os.path.join(src_dir, "*.py")):
                shutil.copy2(f, dst_dir)

# Finally, perform the actual setup
if WRAPPER == "old":
    setup(
        name='hiclassy',
        version=VERSION,
        description='Python interface to the Cosmological Boltzmann code hi_class',
        url='https://hiclass-code.net',
        cmdclass={'build_ext': hiclassy_builder},
        ext_modules=[hiclassy_ext],
        packages = ["hiclassy"],
        package_dir={"hiclassy":"."},
        package_data={'hiclassy': pck_files},
        include_package_data=True,
        zip_safe=False
    )
else:
    setup(
        name='hiclassy',
        version=VERSION,
        description='Python interface to the Cosmological Boltzmann code hi_class',
        url='https://hiclass-code.net',
        cmdclass={'build_ext': hiclassy_builder, 'build_py': hiclassy_build_py},
        ext_modules=[hiclassy_ext],
        packages = ["hiclassy"],
        package_dir={"hiclassy": os.path.join("python","hiclassy")},
        zip_safe=False
    )
