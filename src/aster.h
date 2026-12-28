#ifndef aster_h_
#define aster_h_

#include <math.h>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define EPS pow(10, -9)


int is_na(SEXP x);
int is_missing(SEXP x);
void pascal(int ld, double *bcoef);
int compare( const void *a, const void *b);
int compare2(const void *a, const void *b);
int equalArr(int *arr1, int *arr2, int narr);
void vMax0(int base, int nbase, int sumlim, int *vmax);
double LSE(double *x, int nx);
double rminmax(double *uprob, int nu);
int checkp0(double *uprob, int nu);

void PuUn(double *uprob, int *n, int nu, int nn, double *bcoef, int ld,
	  double *res);
void Pugf(double *uprob, int *n, int nu, int nn, int nmax, double *bcoef,
	  int ld, int *icalc, double *res);
void Puie(double *uprob, int *n, int nu, int npow, int *icalc, double *res); 
void Pums(double *uplog, int *n, int nu, int nn, int nmax, double *lgam,
	  double *lnum, int *icalc, double *res);
void Pugf0(double *uplog, int *n, int nu, int nn, int nmax, double *lgam,
	   int *icalc, double *res);

double Pxy1(double *uprobx, double *uproby, double *uplogx, double *uplogy,
	    double *uprobxy, int nx, int ny, int nux, int nuy, int nuxy,
	    int *ixy, int *iyx, double pux1, double puy1, double *bcoef,
	    int ld);
void A0A1toptop(double *uprobx, double *uplogx, double *uproby, double *uplogy,
		double *uprobxy, int nx, int ny, int nux, int nuy, int nuxy,
		int *ixy, int *iyx, double pdetx, double pdety, double rbg,
		double pfalse, double *lgam, double *lnum,
		double *bcoef, int ld, double *a0a1);
void A0A1topany(double *uprobx, double *uplogx, double *uproby, double *uplogy,
		double *uprobxy, int nx, int ny, int nux, int nuy, int nuxy,
		int *ixy, int *iyx, double pdetx, double pdety, double rbg,
		double pfalse, double *lgam, double *lnum,
		double *bcoef, int ld, double *a0a1);
void A0A1anytop(double *uprobx, double *uplogx, double *uproby, double *uplogy,
		double *uprobxy, int nx, int ny, int nux, int nuy, int nuxy,
		int *ixy, int *iyx, double pdetx, double pdety, double rbg,
		double pfalse, double *lgam, double *lnum,
		double *bcoef, int ld, double *a0a1);
void A0A1anyany(double *uprobx, double *uplogx, double *uproby, double *uplogy,
		double *uprobxy, int nx, int ny, int nux, int nuy, int nuxy,
		int *ixy, int *iyx, double pdetx, double pdety, double rbg,
		double pfalse, double *lgam, double *lnum,
		double *bcoef, int ld, double *a0a1);

#endif
