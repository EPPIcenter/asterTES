#include "aster.h"

/******************************************************************************/
/*                                                                            */
/*                             Pu(U, n) wrapper                               */
/*          special cases, then Pugf (with potential rule for Puie)           */
/*                                                                            */
/******************************************************************************/

void PuUn(double *uprob, int *n, int nu, int nn, double *bcoef, int ld,
	  double *res)
{
  int i, j, nmax, ncalc;
  int *icalc;
  double psum, pmax, prat;

  /* special cases */
  icalc = (int *) R_alloc(nn, sizeof(int));

  ncalc = 0;
  for (i = 0; i < nn; i++) {
    if (n[i] < nu) {
      res[  i] = 0;
      icalc[i] = 0;
    } else if (n[i] == nu) {
      res[i] = 1;
      for (j = 0; j < nu; j++) {
	res[i] *= uprob[j]*(j + 1);
      }
      icalc[i] = 0;
    } else if (n[i] == nu + 1) {
      psum = 0;
      res[i] = 1;
      for (j = 0; j < nu; j++) {
	psum   += uprob[j];
	res[i] *= uprob[j]*(j + 1);
      }
      res[i] *= psum*n[i]/2;
      icalc[i] = 0;
    } else if (nu == 1) {
      res[i] = pow(uprob[0], n[i]);
      icalc[i] = 0;
    } else if (nu == 2) {
      /* (p1 + p2)^n - p1^n - p2^n, p1 >= p2, without cancellation */
      pmax = MAX(uprob[0], uprob[1]);
      prat = MIN(uprob[0], uprob[1])/pmax;
      res[i] = pow(pmax, n[i])*(expm1(n[i]*log1p(prat)) - pow(prat, n[i]));
      icalc[i] = 0;
    } else if (nu == 0) {  // exception: nu == 0 && n == 0; above 
      res[  i] = 0;
      icalc[i] = 0;
    } else {
      icalc[i] = 1;
      ncalc++;
    }
  }
  if (ncalc == 0) {
    return;
  }
  
  nmax = 0;
  for (i = 0; i < nn; i++) {
    if (icalc[i] && nmax < n[i]) {
      nmax = n[i];
    }
  }

  Pugf(uprob, n, nu, nn, nmax, bcoef, ld, icalc, res);  

  /* simple condition to potentially include later */
  /*
  int nmin = nmax;
  for (i = 0; i < nn; i++) {
    if (icalc[i] && nmin > n[i]) {
      nmin = n[i];
    }
  }
  if (nu <= 7 && nmin >= 5*(nu - 2) && rminmax(uprob, nu) > 0.001) {
    Puie(uprob, n, nu, nn, icalc, res);
  } else {
    Pugf(uprob, n, nu, nn, nmax, bcoef, ld, icalc, res);
  }
  */
}

/******************************************************************************/
/*                                                                            */
/*                                Pu(U, n)                                    */
/*                   inclusion-exclusion, simple subsets                      */
/*         n is an int vector (to be used in Pxy() etc), sort upfront         */
/*          original afreq (pi) not changed, subsetted (afreq[U])             */
/*                                                                            */
/******************************************************************************/

// update sump, then calculate sign
void Puie(double *uprob, int *n, int nu, int npow, int *icalc, double *res) 
{
  int i, k, sign, sumv;
  double sump, slog;
  int *v;
  //  double *uprob0;    // for duplication

  v = (int *) R_alloc(nu, sizeof(int));
  //  uprob0 = (double *) R_alloc(nu, sizeof(double));  // for duplication

  for (i = 0; i < nu; i++) {
    v[i] = 0;
  }
  sumv = 0;
  sump = 0;
  // V2: duplicate and sort: decreasing (so that terms are progressively larger),
  //     see how much longer it takes
  //  qsort(uprob0, nu, sizeof(*uprob), compare2);  

  for (k = 0; k < npow; k++) {
    if (icalc[k]) {
      res[k] = 0;
    }
  }

  /* subsets of uprob (mirsa) */
  i    = nu - 1;
  sign = (nu & 1) ? -1 : 1;
  while (sumv < nu) { 
    if (v[i] == 1) {
      v[i] = 0;
      sump -= uprob[i];
      sumv--;     
      i--;
      continue;
    } else {
      v[i] = 1;
      sumv++;
      sump += uprob[i];
      sign = ((nu - sumv) & 1) ? -1 : 1;      
      slog = log(sump);
      for (k = 0; k < npow; k++) {
	if (icalc[k]) {
	  res[k] += sign*exp(n[k]*slog);
	}
      }
      i = nu - 1;
    }
  }
}

/******************************************************************************/
/*                                                                            */
/*                          Pu(U, n) using multisets                          */
/*                       multisets generated using MIRSA                      */
/*                                                                            */
/******************************************************************************/

// multisets
// lgam starts with 1 (log(factorial(0))

/*------------------------------------------------------------------------------
  1. if shorter v, less checking (so v[a] separate)  ### DONE (better) 
  2. 0-based v because why not                       ### DONE  
  3. make a first combination, more clear            ### DONE (better+)
  4. precalculate prod(uprob)*factorial(n)           ### in V2
  5. second while (instead of if)                    ### DONE (better)
------------------------------------------------------------------------------*/

// V1
// lgam: starts with lgamma(1) = factorial(0)
// lnum: starts with log(1)
void Pums(double *uplog, int *n, int nu, int nn, int nmax, double *lgam,
	  double *lnum, int *icalc, double *res)
{
  int i, j, k, a, b, vlast;
  int *v, *vmax;
  double sump, pcomb;
  //  double *uplog0;                                   // for duplication
  double *pv, *pplast;

  a = nu - 1;

  v      = (int *)    R_alloc(a,  sizeof(int));
  vmax   = (int *)    R_alloc(a,  sizeof(int));
  //  uplog0  = (double *) R_alloc(nu, sizeof(double));  // for duplication
  pv     = (double *) R_alloc(a,  sizeof(double));
  pplast = (double *) R_alloc(nmax - a, sizeof(double));  //*** check for neg!!!

  // maybe sort - increasing (so that abs(log(terms)) are progressively larger)
  // *** !!! do not sort - used later; has to be in the same order as uprob
  // V2: duplicate and sort, see how much longer it takes
  //  qsort(uplog0, nu, sizeof(*uplog), compare);  

  /* pplast - partial probs for last category */
  pplast[0] = uplog[a];
  for (i = 1; i < nmax - a; i++) {
    pplast[i] = pplast[i - 1] + uplog[a] - lnum[i];  // uprob^i/factorial(i + 1)
  }

  for (k = 0; k < nn; k++) {
    if (icalc[k]) {
      b = n[k] - a - 1;    // for 0-based
      vMax0(b, a, n[k] - nu, vmax);
    
      for (j = 0; j < a; j++) {
        v[ j] = 0;
        pv[j] = uplog[j];
      }
      vlast = b;                

      pcomb = pplast[vlast] + lgam[n[k]];
      for (j = 0; j < a; j++) {
        pcomb += pv[j];
      }
      sump = exp(pcomb);

      while (!equalArr(v, vmax, a)) {
        i = a - 1; 
        while (vlast == 0 || v[i] == b) {  
          vlast += v[i];
          v[ i] = 0;      
          pv[i] = uplog[i];
          i--;
        }
        v[i]++;
        vlast--;
        pv[i] += uplog[i] - lnum[v[i]]; 

        pcomb = pplast[vlast] + lgam[n[k]];
        for (j = 0; j < a; j++) {
          pcomb += pv[j];
        }
        sump += exp(pcomb);
      }
      res[k] = sump;
    }
  }
}

// V2: pre-calculate all 1's + factorial(n)
//     sometimes a little faster but maybe a little less clear (?)
// lgam: starts with lgamma(1) = factorial(0)
// lnum: starts with log(1)
void Pums2(double *uplog, int *n, int nu, int nn, int nmax,
	   double *lgam, double *lnum, int *icalc, double *res)
{
  int i, j, k, a, b, vlast;
  int *v, *vmax;
  double sump, pcomb, p1, pn1;
  //  double *uplog0;           // for duplication
  double *pv, *pplast;

  a = nu - 1;

  v      = (int *)    R_alloc(a,  sizeof(int));
  vmax   = (int *)    R_alloc(a,  sizeof(int));
  //  uplog0  = (double *) R_alloc(nu, sizeof(double));  // for duplication
  pv     = (double *) R_alloc(a,  sizeof(double));
  pplast = (double *) R_alloc(nmax - a, sizeof(double));  

  p1 = 0;
  for (i = 0; i < nu; i++) {
    p1 += uplog[i];
  }
  // *** !!! do not sort - used later; has to be in the same order as uprob
  // V2: duplicate and sort, see how much longer it takes
  // maybe sort - increasing (so that abs(log(terms)) are progressively larger)
  //  qsort(uplog0, nu, sizeof(*uplog), compare);  

  /* pplast - partial probs for last category */
  pplast[0] = 0;  // vlast = 0, uplog[a]*0 - factorial(1)
  for (i = 1; i <= nmax - a; i++) {
    pplast[i] = pplast[i - 1] + uplog[a] - lnum[i];  // uprob^i/factorial(i + 1)  
  }

  for (k = 0; k < nn; k++) {
    if (icalc[k]) {
      b = n[k] - a - 1;    // 0-based v
      vMax0(b, a, n[k] - nu, vmax);
    
      for (j = 0; j < a; j++) {
        v[ j] = 0;
        pv[j] = 0;
      }
      vlast = b;                

      pn1   = p1 + lgam[n[k]];     // prod(uprob)*factorial(n) 
      pcomb = pn1 + pplast[b];
      sump  = exp(pcomb);

      while (!equalArr(v, vmax, a)) {
        i = a - 1; 
        while (vlast == 0 || v[i] == b) {  
          vlast += v[i];
          v[ i] = 0;      
          pv[i] = 0;
          i--;
        }
        v[i]++;
        vlast--;
        pv[i] += uplog[i] - lnum[v[i]]; 

        pcomb = pn1 + pplast[vlast];
        for (j = 0; j < a; j++) {
          pcomb += pv[j];
        }
        sump += exp(pcomb);
      }
      res[k] = sump;
    }
  }
}

/******************************************************************************/
/*                                                                            */
/*                   Pu(U, n) using a generating function                     */
/*         n is an int vector (to be used in Pxy() etc), sort upfront         */
/*          original afreq (pi) not changed, subsetted (afreq[U])             */
/*                                                                            */
/******************************************************************************/

// Original straightforward GF version, multiplied by n! at the end
// log scale
void Pugf0(double *uplog, int *n, int nu, int nn, int nmax, double *lgam,
	   int *icalc, double *res)
{
  int b, i, j, jj, k;
  double sump;
  double *apow, *aold, *anew, *atmp;

  b = nmax - nu + 1; 
  apow = (double *) R_alloc(b, sizeof(double));
  aold = (double *) R_alloc(b, sizeof(double));  
  anew = (double *) R_alloc(b, sizeof(double));

  // starts with pow 1
  for (j = 0; j < b; j++) {
    anew[j] = uplog[0]*(j + 1) - lgam[j + 1];
  }
  
  for (i = 1; i < nu - 1; i++) {
    atmp = aold;
    aold = anew;
    anew = atmp;
    for (j = 0; j < b; j++) {
      apow[j] = uplog[i]*(j + 1) - lgam[j + 1];
    }
    for (j = 0; j < b; j++) {  
      sump = 0;      
      for (jj = 0; jj <= j; jj++) {  
	sump += exp(apow[jj] + aold[j - jj]);
      }
      anew[j] = log(sump);
    }
  }

  for (j = 0; j < b; j++) {
    apow[j] = uplog[nu - 1]*(j + 1) - lgam[j + 1];
  }
  
  for (k = 0; k < nn; k++) {
    if (icalc[k]) {
      j = n[k] - nu;
      sump = 0;      
      for (jj = 0; jj <= j; jj++) {  
	sump += exp(apow[jj] + anew[j - jj]);
      }
      res[k] = exp(log(sump) + lgam[n[k]]);
    }
  }
}

// Numerically stable version with precalculated binomial coefficients,
// uprob scaled, carrying power of 2
// bcoef starts with n = 0, k = 0
void Pugf(double *uprob, int *n, int nu, int nn, int nmax, double *bcoef,
	  int ld, int *icalc, double *res)
{
  int b, i, j, jj, k, jmat, e, emax;
  double psum, sump, psc, rmax;
  double *apow, *aold, *anew, *atmp;

  b = nmax - nu + 1;
  apow = (double *) R_alloc(b, sizeof(double));
  aold = (double *) R_alloc(b, sizeof(double));  
  anew = (double *) R_alloc(b, sizeof(double));

  psum = 0;
  for (i = 0; i < nu; i++) {
    psum += uprob[i];
  }

  /* first row */
  psc = uprob[0]/psum;               // scaled uprob
  frexp(psc, &e);  
  anew[0] = ldexp(psc, -e);
  for (j = 1; j < b; j++) {
    anew[j] = anew[j - 1]*psc;
  }
  emax = e;

  /* middle rows */
  for (i = 1; i < nu - 1; i++) {
    atmp = aold;                     // swap aold anew pointers
    aold = anew;
    anew = atmp;
    psc  = uprob[i]/psum;
    apow[0] = psc;
    for (j = 1; j < b; j++) {
      apow[j] = apow[j - 1]*psc;
    }
    rmax = 0;                       // row max
    for (j = 0; j < b; j++) {
      jmat = i + j + 1;             // icol in the nu x nmax 0-based matrix
      sump = 0;
      for (jj = 0; jj <= j; jj++) {  
	// jmat becomes a row in bcoef {n \choose k} lower triangular matrix
	sump += bcoef[(jj + 1)*ld + jmat]*apow[jj]*aold[j - jj];	
      }
      anew[j] = sump;
      if (sump > rmax) {
	rmax = sump;
      }
    }
    frexp(rmax, &e);
    for (j = 0; j < b; j++) {
      anew[j] = ldexp(anew[j], -e);
    }
    emax += e;
  }

  /* last row: needed entries only */
  psc = uprob[nu - 1]/psum;
  apow[0] = psc;
  for (j = 1; j < b; j++) {
    apow[j] = apow[j - 1]*psc;
  }
  for (k = 0; k < nn; k++) {
    if (icalc[k]) {
      j = n[k] - nu;
      sump = 0;
      for (jj = 0; jj <= j; jj++) {
	sump += bcoef[(jj + 1)*ld + n[k]]*apow[jj]*anew[j - jj];	
      }
      res[k] = exp(log(sump) + emax*M_LN2 + n[k]*log(psum));
    }
  }
}

/******************************************************************************/
/*                                                                            */
/*                  R-facing wrapper of general PuUn(U, n)                    */
/*                                                                            */
/******************************************************************************/

SEXP PuUnR(SEXP Ru, SEXP Rn, SEXP Rprob, SEXP Rbcoef, SEXP Rld)
{
  int nu, nn, i, nmax, ld, cbcoef, cld, nprotect;
  int *u1, *n;
  double *prob, *uprob, *bcoef, *res;
  SEXP Rres;

  nprotect = 0;
  Ru    = PROTECT(Rf_coerceVector(Ru,    INTSXP));  nprotect++;
  Rn    = PROTECT(Rf_coerceVector(Rn,    INTSXP));  nprotect++;
  Rprob = PROTECT(Rf_coerceVector(Rprob, REALSXP)); nprotect++;

  u1   = INTEGER(Ru);            // 1-based
  n    = INTEGER(Rn);
  prob = REAL(Rprob);
  nu   = Rf_length(Ru);
  nn   = Rf_length(Rn);

  Rres = PROTECT(Rf_allocVector(REALSXP, nn)); nprotect++;
  res  = REAL(Rres);

  uprob = (double *) R_alloc(nu, sizeof(double));

  /* check if bcoef needs to be calculated */
  cbcoef = is_missing(Rbcoef);
  cld    = is_missing(Rld);
  
  /* calculate bcoef if needed */
  nmax = 0;
  for (i = 0; i < nn; i++) {
    if (nmax < n[i]) {
      nmax = n[i];
    }
  }  
  if (cbcoef || cld) {
    ld = nmax + 1;
    Rbcoef = PROTECT(Rf_allocVector(REALSXP, ld*ld)); nprotect++;
    bcoef = REAL(Rbcoef);    
    pascal(ld, bcoef);
  } else {
    Rbcoef = PROTECT(Rf_coerceVector(Rbcoef, REALSXP)); nprotect++;
    Rld    = PROTECT(Rf_coerceVector(Rld,    INTSXP));  nprotect++;    
    bcoef = REAL(Rbcoef);
    ld    = INTEGER(Rld)[0];  //*** alternatively, sqrt(Rf_length(Rbcoef))
    if (ld < nmax + 1) {              
      Rf_error("ld is too small");
    }
  }

  /* uprob */
  for (i = 0; i < nu; i++) {
    uprob[i] = prob[u1[i] - 1];
  }

  /* check if any of uprob are 0 */
  if (checkp0(uprob, nu)) {
    for (i = 0; i < nn; i++) {
      res[i] = 0;
    }
    Rf_warning("zeros in prob");
    UNPROTECT(nprotect);
    return Rres;
  }

  PuUn(uprob, n, nu, nn, bcoef, ld, res);

  UNPROTECT(nprotect);
  return Rres;
}

/******************************************************************************/
/*                                                                            */
/*                       R-facing wrapper of Puie(U, n)                       */
/*                                                                            */
/******************************************************************************/

SEXP PuieR(SEXP Ru, SEXP Rn, SEXP Rprob)
{
  int nu, nn, i, j, ncalc, nprotect;
  int *u1, *n, *icalc;
  double *prob, *uprob, *res;
  SEXP Rres;

  nprotect = 0;
  Ru    = PROTECT(Rf_coerceVector(Ru,    INTSXP));  nprotect++;
  Rn    = PROTECT(Rf_coerceVector(Rn,    INTSXP));  nprotect++;
  Rprob = PROTECT(Rf_coerceVector(Rprob, REALSXP)); nprotect++;

  u1   = INTEGER(Ru);            // 1-based
  n    = INTEGER(Rn);
  prob = REAL(Rprob);
  nu   = Rf_length(Ru);
  nn   = Rf_length(Rn);

  Rres = PROTECT(Rf_allocVector(REALSXP, nn)); nprotect++;
  res  = REAL(Rres);

  uprob = (double *) R_alloc(nu, sizeof(double));
  icalc = (int *) R_alloc(nn, sizeof(int));

  /* uprob */
  for (i = 0; i < nu; i++) {
    uprob[i] = prob[u1[i] - 1];
  }

  /* check if any of uprob are 0 */
  if (checkp0(uprob, nu)) {
    for (i = 0; i < nn; i++) {
      res[i] = 0;
    }
    Rf_warning("zeros in prob");    
    UNPROTECT(nprotect);
    return Rres;
  }

  /* special cases */
  ncalc = 0;
  for (i = 0; i < nn; i++) {
    if (n[i] < nu) {
      res[  i] = 0;
      icalc[i] = 0;
    } else if (n[i] == nu) {
      res[i] = 1;
      for (j = 0; j < nu; j++) {
	res[i] *= uprob[j]*(j + 1);
      }
      icalc[i] = 0;
    } else if (nu == 1) {
      res[i] = pow(uprob[0], n[i]);
      icalc[i] = 0;
    } else if (nu == 0) {  // optional here; exception: nu == 0 && n == 0; above 
      res[  i] = 0;
      icalc[i] = 0;
    } else {
      icalc[i] = 1;
      ncalc++;
    }
  }
  if (ncalc == 0) {
    UNPROTECT(nprotect);
    return Rres;
  }

  Puie(uprob, n, nu, nn, icalc, res);

  UNPROTECT(nprotect);
  return Rres;
}

/******************************************************************************/
/*                                                                            */
/*                       R-facing wrapper of Pums(U, n)                       */
/*                                                                            */
/******************************************************************************/

SEXP PumsR(SEXP Ru, SEXP Rn, SEXP Rprob, SEXP Rplog, SEXP Rlgam, SEXP Rlnum)
{
  int nu, nn, i, j, nmax, clgam, clnum, cplog, ncalc, nprotect;
  int *u1, *n, *icalc;
  double rlog;
  double *prob, *plog, *uplog, *lgam, *lnum, *res;
  SEXP Rres;

  nprotect = 0;
  Ru    = PROTECT(Rf_coerceVector(Ru,    INTSXP));  nprotect++;
  Rn    = PROTECT(Rf_coerceVector(Rn,    INTSXP));  nprotect++;
  Rprob = PROTECT(Rf_coerceVector(Rprob, REALSXP)); nprotect++;

  u1   = INTEGER(Ru);            // 1-based
  n    = INTEGER(Rn);
  prob = REAL(Rprob);
  nu   = Rf_length(Ru);
  nn   = Rf_length(Rn);

  Rres = PROTECT(Rf_allocVector(REALSXP, nn)); nprotect++;
  res  = REAL(Rres);

  uplog = (double *) R_alloc(nu, sizeof(double));
  icalc = (int *) R_alloc(nn, sizeof(int));

  nmax = -1;  // min to allocate nmax + 1
  for (i = 0; i < nn; i++) {
    if (nmax < n[i]) {
      nmax = n[i];
    }
  }  

  /* check if lgam, lnum, aflog need to be calculated */
  clgam = is_missing(Rlgam);
  clnum = is_missing(Rlnum);
  cplog = is_missing(Rplog);

  /* calculate lgam, lnum, plog if not provided */
  if (clgam) {
    Rlgam = PROTECT(Rf_allocVector(REALSXP, nmax + 1)); nprotect++;
    lgam = REAL(Rlgam);
    for (i = 0; i < nmax + 1; i++) {
      lgam[i] = lgamma(i + 1);
    }
  } else {
    Rlgam = PROTECT(Rf_coerceVector(Rlgam, REALSXP)); nprotect++;
    lgam = REAL(Rlgam);
  }
  if (clnum) {
    Rlnum = PROTECT(Rf_allocVector(REALSXP, nmax + 1)); nprotect++;
    lnum = REAL(Rlnum);
    for (i = 0; i < nmax + 1; i++) {
      lnum[i] = log(i + 1);      
    }
  } else {
    Rlnum = PROTECT(Rf_coerceVector(Rlnum, REALSXP)); nprotect++;
    lnum = REAL(Rlnum);
  }
  if (!cplog) {
    Rplog = PROTECT(Rf_coerceVector(Rplog, REALSXP)); nprotect++;
    plog = REAL(Rplog);
  }

  /* uplog */
  for (i = 0; i < nu; i++) {
    if (cplog) {
      uplog[i] = log(prob[u1[i] - 1]);
    } else {
      uplog[i] = plog[u1[i] - 1];
    }
  }
  /* check if any of uprob are 0 */
  for (i = 0; i < nu; i++) {
    if (uplog[i] == R_NegInf) {
      for (j = 0; j < nn; j++) {
	res[j] = 0;
      }
      Rf_warning("zeros in prob");      
      UNPROTECT(nprotect);
      return Rres;
    }
  }

  /* special cases */
  ncalc = 0;
  for (i = 0; i < nn; i++) {
    if (n[i] < nu) {
      res[  i] = 0;
      icalc[i] = 0;
    } else if (n[i] == nu) {
      rlog = 0;
      for (j = 0; j < nu; j++) {
	rlog += uplog[j];
      }
      rlog += lgam[nu];
      res[  i] = exp(rlog);
      icalc[i] = 0;
    } else if (nu == 1) {
      rlog = (*uplog)*n[i];
      res[  i] = exp(rlog);
      icalc[i] = 0;
    } else if (nu == 0) {  // exception: nu == 0 && n == 0; above 
      res[  i] = 0;
      icalc[i] = 0;
    } else {
      icalc[i] = 1;
      ncalc++;
    }
  }
  if (ncalc == 0) {
    UNPROTECT(nprotect);
    return Rres;
  }

  Pums(uplog, n, nu, nn, nmax, lgam, lnum, icalc, res);

  UNPROTECT(nprotect);
  return Rres;
}

/******************************************************************************/
/*                                                                            */
/*                     R-facing wrapper of Pugf0(U, n)                        */
/*                                                                            */
/******************************************************************************/

SEXP Pugf0R(SEXP Ru, SEXP Rn, SEXP Rprob, SEXP Rplog, SEXP Rlgam)
{
  int nu, nn, i, j, nmax, clgam, cplog, ncalc, nprotect;
  int *u1, *n, *icalc;
  double rlog;
  double *prob, *plog, *uplog, *lgam, *res;
  SEXP Rres;

  nprotect = 0;
  Ru    = PROTECT(Rf_coerceVector(Ru,    INTSXP));  nprotect++;
  Rn    = PROTECT(Rf_coerceVector(Rn,    INTSXP));  nprotect++;
  Rprob = PROTECT(Rf_coerceVector(Rprob, REALSXP)); nprotect++;

  u1   = INTEGER(Ru);            // 1-based
  n    = INTEGER(Rn);
  prob = REAL(Rprob);
  nu   = Rf_length(Ru);
  nn   = Rf_length(Rn);

  Rres = PROTECT(Rf_allocVector(REALSXP, nn)); nprotect++; 
  res  = REAL(Rres);

  uplog = (double *) R_alloc(nu, sizeof(double));
  icalc = (int *) R_alloc(nn, sizeof(int));

  nmax = -1;  // min to allocate nmax + 1
  for (i = 0; i < nn; i++) {
    if (nmax < n[i]) {
      nmax = n[i];
    }
  }  

  /* check if lgam, lnum, aflog need to be calculated */
  clgam = is_missing(Rlgam);
  cplog = is_missing(Rplog);

  /* calculate lgam, lnum, plog if not provided */
  if (clgam) {
    Rlgam = PROTECT(Rf_allocVector(REALSXP, nmax + 1)); nprotect++;
    lgam = REAL(Rlgam);
    for (i = 0; i < nmax + 1; i++) {
      lgam[i] = lgamma(i + 1);
    }
  } else {
    Rlgam = PROTECT(Rf_coerceVector(Rlgam, REALSXP)); nprotect++;
    lgam = REAL(Rlgam);
  }
  if (!cplog) {
    Rplog = PROTECT(Rf_coerceVector(Rplog, REALSXP)); nprotect++;
    plog = REAL(Rplog);
  }

  /* uplog */
  for (i = 0; i < nu; i++) {
    if (cplog) {
      uplog[i] = log(prob[u1[i] - 1]);
    } else {
      uplog[i] = plog[u1[i] - 1];
    }
  }
  /* check if any of uprob are 0 */
  for (i = 0; i < nu; i++) {
    if (uplog[i] == R_NegInf) {
      for (j = 0; j < nn; j++) {
	res[j] = 0;
      }
      Rf_warning("zeros in prob");      
      UNPROTECT(nprotect);
      return Rres;
    }
  }

  /* special cases */ 
  ncalc = 0;
  for (i = 0; i < nn; i++) {
    if (n[i] < nu) {
      res[  i] = 0;
      icalc[i] = 0;
    } else if (n[i] == nu) {
      rlog = 0;
      for (j = 0; j < nu; j++) {
	rlog += uplog[j];
      }
      rlog += lgam[nu];
      res[  i] = exp(rlog);
      icalc[i] = 0;
    } else if (nu == 1) {
      rlog = (*uplog)*n[i];
      res[  i] = exp(rlog);
      icalc[i] = 0;
    } else if (nu == 0) {  // exception: nu == 0 && n == 0; above 
      res[  i] = 0;
      icalc[i] = 0;
    } else {
      icalc[i] = 1;
      ncalc++;
    }
  }
  if (ncalc == 0) {
    UNPROTECT(nprotect);
    return Rres;
  }

  Pugf0(uplog, n, nu, nn, nmax, lgam, icalc, res);

  UNPROTECT(nprotect);
  return Rres;
}

/******************************************************************************/
/*                                                                            */
/*                      R-facing wrapper of Pugf(U, n)                        */
/*                                                                            */
/******************************************************************************/

SEXP PugfR(SEXP Ru, SEXP Rn, SEXP Rprob, SEXP Rbcoef, SEXP Rld)
{
  int nu, nn, ld, i, j, nmax, cbcoef, cld, ncalc, nprotect;
  int *u1, *n, *icalc;
  double *prob, *uprob, *bcoef, *res;
  SEXP Rres;

  nprotect = 0;
  Ru    = PROTECT(Rf_coerceVector(Ru,    INTSXP));  nprotect++;
  Rn    = PROTECT(Rf_coerceVector(Rn,    INTSXP));  nprotect++;
  Rprob = PROTECT(Rf_coerceVector(Rprob, REALSXP)); nprotect++;

  u1   = INTEGER(Ru);            // 1-based
  n    = INTEGER(Rn);
  prob = REAL(Rprob);
  nu   = Rf_length(Ru);
  nn   = Rf_length(Rn);

  Rres = PROTECT(Rf_allocVector(REALSXP, nn)); nprotect++; 
  res  = REAL(Rres);

  uprob = (double *) R_alloc(nu, sizeof(double));
  icalc = (int *) R_alloc(nn, sizeof(int));

  nmax = 0;  // min to allocate nmax + 1
  for (i = 0; i < nn; i++) {
    if (nmax < n[i]) {
      nmax = n[i];
    }
  }

  /* check if bcoef needs to be calculated */
  cbcoef = is_missing(Rbcoef);
  cld    = is_missing(Rld);

  /* calculate bcoef if not provided or ld is missing */
  if (cbcoef || cld) {
    ld = nmax + 1;
    Rbcoef = PROTECT(Rf_allocVector(REALSXP, ld*ld)); nprotect++;
    bcoef = REAL(Rbcoef);    
    pascal(ld, bcoef);
  } else {
    Rbcoef = PROTECT(Rf_coerceVector(Rbcoef, REALSXP)); nprotect++;
    Rld    = PROTECT(Rf_coerceVector(Rld,    INTSXP));  nprotect++;    
    bcoef = REAL(Rbcoef);
    ld    = INTEGER(Rld)[0];
    if (ld < nmax + 1) {
      Rf_error("ld is too small");
    }
  }

  /* uprob */
  for (i = 0; i < nu; i++) {
    uprob[i] = prob[u1[i] - 1];
  }

  /* check if any of uprob are 0 */
  if (checkp0(uprob, nu)) {
    for (i = 0; i < nn; i++) {
      res[i] = 0;
    }
    Rf_warning("zeros in prob");    
    UNPROTECT(nprotect);
    return Rres;
  }

  /* special cases */ 
  ncalc = 0;
  for (i = 0; i < nn; i++) {
    if (n[i] < nu) {
      res[  i] = 0;
      icalc[i] = 0;
    } else if (n[i] == nu) {
      res[i] = 1;
      for (j = 0; j < nu; j++) {
	res[i] *= uprob[j]*(j + 1);
      }
      icalc[i] = 0;
    } else if (nu == 1) {
      res[i] = pow(uprob[0], n[i]);
      icalc[i] = 0;
    } else if (nu == 0) {  // exception: nu == 0 && n == 0; above 
      res[  i] = 0;
      icalc[i] = 0;
    } else {
      icalc[i] = 1;
      ncalc++;
    }
  }
  if (ncalc == 0) {
    UNPROTECT(nprotect);
    return Rres;
  }

  Pugf(uprob, n, nu, nn, nmax, bcoef, ld, icalc, res);

  UNPROTECT(nprotect);
  return Rres;
}

/******************************************************************************/
/*                                                                            */
/*                       R-facing wrapper of pascal(n)                        */
/*                                                                            */
/******************************************************************************/

SEXP pascalR(SEXP Rn)
{
  int n, ld;
  double *bcoef;
  SEXP Rbcoef;

  Rn = PROTECT(Rf_coerceVector(Rn, INTSXP));
  n = INTEGER(Rn)[0];

  ld = n + 1;
  
  Rbcoef = PROTECT(Rf_allocVector(REALSXP, ld*ld));
  bcoef = REAL(Rbcoef);

  pascal(ld, bcoef);

  UNPROTECT(2);
  return Rbcoef;
}

//*** temp, |U| + 1 = n, log scale
/*
    } else if (n[i] == nu + 1) {
      rlog = 0;
      psum = 0;
      for (j = 0; j < nu; j++) {
	rlog += uplog[j];
	psum += uprob[j];
      }
      res[i] = exp(rlog + log(psum) + lgamma(n[i] + 1) - M_LN2);      
      icalc[i] = 0;
      }
*/


