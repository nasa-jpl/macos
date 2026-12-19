/*
 * mac_pin_libgfortran.c -- keep libgfortran loaded until MATLAB exits (macOS only).
 *
 * Linked into the gfortran MEX bundles on macOS (app/mmacos, app/GMI) by their
 * Makefiles' Darwin branches and by the mmacos CMake build; nothing calls it.
 * Its constructor runs once, when MATLAB loads the MEX.
 *
 * Why (found 2026-12-18 with Homebrew GCC 16.2, MATLAB R2026b, macOS 27.3):
 * the first Fortran file read in the MEX (macos.load_rx, GMI's prescription
 * load) makes libgfortran register a thread-specific-data destructor on
 * MATLAB's interpreter thread.  At exit MATLAB unloads the MEX, and with it
 * libgfortran, which nothing else holds; the interpreter thread then ends and
 * calls that destructor in unmapped memory: "Segmentation violation" in
 * _pthread_tsd_cleanup, and `matlab -batch` ends with status 137 after the
 * work has finished.  Tagging libgfortran RTLD_NODELETE keeps its code mapped
 * until the process exits, and MATLAB then exits 0.  Not seen with GCC 16.1 /
 * R2024a / macOS 26.7; harmless there (MAC_PORT.md, the record of 2026-12-19).
 */
#if defined(__APPLE__)
#include <dlfcn.h>

/* Any libgfortran export will do: dladdr() names the image it lives in. */
extern void _gfortran_st_write(void *);

__attribute__((constructor))
static void mac_pin_libgfortran(void)
{
    Dl_info info;
    if (dladdr((const void *)&_gfortran_st_write, &info) && info.dli_fname)
        (void)dlopen(info.dli_fname, RTLD_NOW | RTLD_NOLOAD | RTLD_NODELETE);
}
#endif
