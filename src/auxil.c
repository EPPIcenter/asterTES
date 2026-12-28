#include "aster.h"

/* NA, NaN, NULL, empty */
int is_na(SEXP x)
{
  int res;

  switch(TYPEOF(x)) {
    case LGLSXP:
      res = (LOGICAL(x)[0] == NA_LOGICAL);
      break;
    case INTSXP:
      res = (INTEGER(x)[0] == NA_INTEGER);
      break;
    case REALSXP:
      res = ISNAN(REAL(x)[0]);  // 1 for NA and NaN
      break;
    case STRSXP:
      res = (STRING_ELT(x, 0) == NA_STRING);
      break;
      /* 
    case NILSXP:  // in case want a different behavior for NULL; otherwise 1
      res = 0;
      break;
      */
    default:
      res = 1;
  }

  return res;
}

int is_missing(SEXP x)
{
  int miss = TYPEOF(x) == NILSXP || Rf_length(x) == 0 || is_na(x);
  return miss;
}

/* for qsort() */
/* increasing */
int compare(const void *a, const void *b)
{
  double x, y;
  x = *(double *)a;
  y = *(double *)b;
  return (x > y) - (x < y);
}

/* decreasing */
int compare2(const void *a, const void *b)
{
  double x, y;
  x = *(double *)a;
  y = *(double *)b;
  return (x < y) - (x > y);
}

/* check if int arrays are equal */
int equalArr(int *arr1, int *arr2, int narr)
{
  int i;
  for (i = 0; i < narr; i++) {
    if (arr1[i] != arr2[i]) {
      return 0;
    }
  }
  return 1;
}

/* limit vector */
/* special case of vMax when base is a scalar (same for each position) */
void vMax0(int base, int nbase, int sumlim, int *vmax)
{
  int i, rem;
  for (i = 0; i < nbase; i++) {
    vmax[i] = 0;
  }
  rem = sumlim;
  i = 0;
  while (rem > 0) {
    vmax[i] = MIN(base, rem);
    rem -= base;
    i++;
  }
}

double LSE(double *x, int nx)
{
  int i;
  double a, sum;

  a = x[0];
  for (i = 1; i < nx; i++) {
    a = x[i] > a ? x[i] : a;
  }
  
  if (a == R_NegInf) {     // all terms are 0 on the regular scale
    return a;
  }

  sum = 0;
  for (i = 0; i < nx; i++) {
    sum += exp(x[i] - a);
  }

  return a + log(sum);
}

/* Binomial coefficients using Pascal triangle */
/* column-major, lower triangular matrix, start n = 0, k = 0, ld = nmax + 1 */
void pascal(int ld, double *bcoef)
{
  int i, n, k;
  for (i = 0; i < ld*ld; i++) {
    bcoef[i] = 0;
  }

  for (n = 0; n < ld; n++) {
    bcoef[n] = 1;                   // k = 0
    for (k = 1; k <= n; k++) {  
      bcoef[k*ld + n] = bcoef[(k - 1)*ld + n - 1] + bcoef[k*ld + n - 1];
    }
  }
}

/* min(uprob)/max(uprob); assumes no zeros in uprob */
// rm if not needed
double rminmax(double *uprob, int nu)
{
  int i;
  double pmin, pmax;

  pmin = uprob[0];
  pmax = uprob[0];
  for (i = 0; i < nu; i++) {
    if (uprob[i] < pmin) pmin = uprob[i];
    if (uprob[i] > pmax) pmax = uprob[i];
  }
  return pmin/pmax;
}

/* check if any uprob are 0; 1 means zeros are present */
int checkp0(double *uprob, int nu)
{
  int i;

  for (i = 0; i < nu; i++) {
    if (uprob[i] == 0) {
      return 1;
    }
  }
  return 0;
}
	
      
  
