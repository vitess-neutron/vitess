/**
  Wrapper routines used to map cpgplot API entries to g2 library calls.
*/
#ifndef cpgplot_h
#define cpgplot_h

#ifdef __cplusplus
extern "C" {
#endif

extern int gselec;

/** initialize cpgplot device */
int cpgopen(const char *device);
/** close devices */
void cpgclos(void);
/** set selected device */
void cpgslct(int id);
/** set evironment frame (xmin,xmax), (ymin,ymax), just=1, axis=0 */
void cpgenv(float xmin, float xmax, float ymin, float ymax, int just, int axis);
/** move with pen down to */
void cpgdraw(float x, float y);
/** 3 labels x label, y label, top label */
void cpglab(const char *xlbl, const char *ylbl, const char *toplbl);
/** move pen up to (x,y) */
void cpgmove(float x, float y);
/** draw symbol at (xpt, ypt) 23=cross, 22=circle, otherwise point */
void cpgpt1(float x, float y, int symbol);
/** set character height, always 1.2 */
void cpgsch(float size);
/** set color index */
void cpgsci(int ci);
/** draw circle */
void cpgcirc(float xcenter, float ycenter, float radius);
/** set font size */
void cpgsfs(int fs);
/** set line width */
void cpgslw(int lw);

#ifdef __cplusplus
}
#endif
#endif /* cpgplot_h */
