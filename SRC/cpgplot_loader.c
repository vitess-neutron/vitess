/*
  Lazy loader for cpgplot
*/

#include "cpgplot.h"
#include <stdio.h>

int gselec = 3;

#ifndef WIN32 /* Windows: link cpgplot_lib directly */
#ifdef __APPLE__
#define LIBRARY_NAME "libcpgplot.dylib"
#else
#define LIBRARY_NAME "libcpgplot.so"
#endif

#include <dlfcn.h>

typedef struct
{
  void *handle;
  int **gselec_p;
  int (*cpgopen)(const char *device);
  void (*cpgslct)(int sel);
  void (*cpgclos)(void);
  void (*cpgenv)(float xmin, float xmax, float ymin, float ymax, int just, int axis);
  void (*cpgdraw)(float x, float y);
  void (*cpglab)(const char *xlbl, const char *ylbl, const char *toplbl);
  void (*cpgmove)(float x, float y);
  void (*cpgpt1)(float x, float y, int symbol);
  void (*cpgsch)(float size);
  void (*cpgsci)(int ci);
  void (*cpgcirc)(float xcenter, float ycenter, float radius);
  void (*cpgsfs)(int fs);
  void (*cpgslw)(int lw);
} cpgplot_api;

static cpgplot_api api = {0};
static int api_loaded = 0;

static int load_library()
{
  if (api_loaded) return 1;
  api_loaded = 1; /* do not retry if it fails */

  api.handle = dlopen(LIBRARY_NAME, RTLD_LAZY);
  if (!api.handle) {
    fprintf(stderr, "visualization: %s\n", dlerror());
    return 0;
  }
  api.gselec_p = dlsym(api.handle, "gselec_p");
  if (api.gselec_p) {
    *api.gselec_p = &gselec;
  } else {
    fprintf(stderr, "Error while initialising cpgplot\n");
    dlclose(api.handle);
    api.handle = NULL;
    return 0;
  }
  api.cpgopen = dlsym(api.handle, "cpgopen");
  api.cpgslct = dlsym(api.handle, "cpgslct");
  api.cpgclos = dlsym(api.handle, "cpgclos");
  api.cpgenv = dlsym(api.handle, "cpgenv");
  api.cpgdraw = dlsym(api.handle, "cpgdraw");
  api.cpglab = dlsym(api.handle, "cpglab");
  api.cpgmove = dlsym(api.handle, "cpgmove");
  api.cpgpt1 = dlsym(api.handle, "cpgpt1");
  api.cpgsch = dlsym(api.handle, "cpgsch");
  api.cpgsci = dlsym(api.handle, "cpgsci");
  api.cpgcirc = dlsym(api.handle, "cpgcirc");
  api.cpgsfs = dlsym(api.handle, "cpgsfs");
  api.cpgslw = dlsym(api.handle, "cpgslw");
  return 1;
}

static void unload_library()
{
  if (api_loaded) {
    cpgplot_api empty = {0};
    dlclose(api.handle);
    api = empty;
    api_loaded = 0;
  }
}

#define WRAP_VOID(func, ...) \
do { \
  if (load_library() && api.func) { \
    api.func(__VA_ARGS__); \
  } \
} while (0)


int cpgopen(const char *device)
{
  if (load_library() && api.cpgopen) {
    return api.cpgopen(device);
  }
  return 0;
}

void cpgclos(void)
{
  WRAP_VOID(cpgclos);
  unload_library();
}

void cpgslct(int id)
{
  WRAP_VOID(cpgslct, id);
}

void cpgenv(float xmin, float xmax, float ymin, float ymax, int just, int axis)
{
  WRAP_VOID(cpgenv, xmin, xmax, ymin, ymax, just, axis);
}

void cpgdraw(float x, float y)
{
  WRAP_VOID(cpgdraw, x, y);
}

void cpglab(const char *xlbl, const char *ylbl, const char *toplbl)
{
  WRAP_VOID(cpglab, xlbl, ylbl, toplbl);
}

void cpgmove(float x, float y)
{
  WRAP_VOID(cpgmove, x, y);
}

void cpgpt1(float x, float y, int symbol)
{
  WRAP_VOID(cpgpt1, x, y, symbol);
}

void cpgsch(float size)
{
  WRAP_VOID(cpgsch, size);
}

void cpgsci(int ci)
{
  WRAP_VOID(cpgsci, ci);
}

void cpgcirc(float xcenter, float ycenter, float radius)
{
  WRAP_VOID(cpgcirc, xcenter, ycenter, radius);
}

void cpgsfs(int fs)
{
  WRAP_VOID(cpgsfs, fs);
}

void cpgslw(int lw)
{
  WRAP_VOID(cpgslw, lw);
}
#endif /* #ifndef WIN32 */
