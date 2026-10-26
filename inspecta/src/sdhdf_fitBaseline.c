//  Copyright (C) 2019, 2020, 2021, 2022 George Hobbs

/*
 *    This file is part of INSPECTA.
 *
 *    INSPECTA is free software: you can redistribute it and/or modify
 *    it under the terms of the GNU General Public License as published by
 *    the Free Software Foundation, either version 3 of the License, or
 *    (at your option) any later version.
 *    INSPECTA is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *    GNU General Public License for more details.
 *    You should have received a copy of the GNU General Public License
 *    along with INSPECTA.  If not, see <http://www.gnu.org/licenses/>.
 */

//
// Software to measure, analyse and remove baselines from SDHDF data sets
//
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include "inspecta.h"
#include "hdf5.h"
#include <cpgplot.h>
#include "TKfit.h"

#define VNUM "v0.1"
#define MAX_EXCLUDE 64
#define MAX_SINE_TONES 16
void loadBaselineRegions(char *fname, float *baselineX1,float *baselineX2,int *nBaseline);

//
// Baseline methods: -method selects exactly ONE of seven, REQUIRED (no
// default -- e.g. -edgeavg N alone otherwise silently falls back to a
// near-useless constant fit instead of erroring), all mutually exclusive
// by construction (a single string, not a set of booleans that could
// conflict) and completely independent of -timeavg/-edgeavg (below --
// those pick WHICH spectrum gets fit/subtracted; -method picks HOW):
//
//   polynomial, chebyshev, legendre, hermite  -- one of four polynomial-
//     family bases, all fit the same way (ordinary linear least squares,
//     TKleastSquares_svd_noErr, against the non-excluded channels,
//     coefficients 0..nfit-1). Modelled on dysh's `Spectrum.baseline()`
//     (https://dysh.readthedocs.io), which offers the same four choices via
//     astropy.modeling for the same reason: a plain power-series polynomial
//     (-method polynomial -- this tool's original, only, behaviour before
//     -method existed) gets numerically ill-conditioned at higher degree,
//     since its terms are not orthogonal
//     over the fit window; chebyshev/legendre/hermite are orthogonal on a
//     bounded domain (channel offset normalized by the band's half-
//     bandwidth before evaluating the recurrence, mirroring astropy's
//     Model(domain=...) mapping to [-1,1] -- polynomial keeps evaluating
//     the raw (freq-fc) value instead), so higher -nfit stays well-
//     conditioned there. A global polynomial of ANY of these four is still
//     one function with one dominant spatial scale, no matter how
//     orthogonal its basis: representing MULTI-PERIOD ripple (several
//     superimposed standing-wave periods at once -- confirmed on real P737
//     Orion KL 22 GHz data: simultaneous ~8.3, 5.0, 4.2, 3.6, 3.1 MHz
//     components across one 25 MHz window) would need degree high enough to
//     resolve the shortest period, which then overfits the line and the
//     noise -- see arpls/multisine below for that case.
//
//   arpls -- asymmetrically reweighted penalized least squares (Baek, Park, Ahn
// & Choi 2015, Analyst 140, 250). Unlike the polynomial-family fits above,
// the baseline is a smooth non-parametric curve (a discrete
// second-derivative-penalized least-squares fit, i.e. a Whittaker smoother)
// whose weights are iteratively, asymmetrically reweighted so points sitting
// above the current baseline estimate (peaks/lines) are downweighted
// automatically. This follows multi-period ripple no single global
// polynomial family can, without needing the ripple period matched to a
// masked/unmasked channel split by hand. -excludeFreq/-excludeFile regions
// are still honoured as a hard mask (weight permanently 0 there) on top of
// the automatic reweighting, for known strong lines where relying on the
// soft downweighting alone would be less robust.
//
// The normal equations (W + lambda*D'D) z = W y, D the discrete
// second-difference operator, are pentadiagonal (D'D has bandwidth 2) and
// symmetric positive definite for lambda>0, so they are solved by a
// direct banded Cholesky factorisation -- O(n) per iteration, not the
// O(n^3) a dense solver would cost (this runs once per dump per
// polarisation, so the difference is the whole approach being practical
// or not).

// Banded storage convention for a symmetric pentadiagonal n x n matrix A
// (bandwidth 2): diag[i]=A[i][i]; off1[i]=A[i][i-1] for i>=1 (off1[0]
// unused); off2[i]=A[i][i-2] for i>=2 (off2[0],off2[1] unused). The
// Cholesky factor L uses the identical storage layout.
static void arplsBandedCholesky(double *diag,double *off1,double *off2,int n,
				 double *Ldiag,double *Loff1,double *Loff2)
{
  int i;
  double s;
  for (i=0;i<n;i++)
    {
      Loff2[i] = (i>=2) ? off2[i]/Ldiag[i-2] : 0.0;
      if (i>=1)
	{
	  s = off1[i];
	  if (i>=2) s -= Loff2[i]*Loff1[i-1];
	  Loff1[i] = s/Ldiag[i-1];
	}
      else
	Loff1[i] = 0.0;

      s = diag[i];
      if (i>=1) s -= Loff1[i]*Loff1[i];
      if (i>=2) s -= Loff2[i]*Loff2[i];
      // s can go slightly negative from roundoff when a weight is ~0;
      // A = W + lambda*D'D is PSD (PD whenever lambda>0), so clamp rather
      // than propagate a NaN from sqrt of a tiny negative number.
      Ldiag[i] = sqrt(s>0.0 ? s : 0.0);
    }
}

// Solve A x = rhs given A's Cholesky factor (banded storage above).
static void arplsBandedSolve(double *Ldiag,double *Loff1,double *Loff2,double *rhs,int n,double *x)
{
  int i;
  double s;
  double *ytmp = (double *)malloc(sizeof(double)*n);
  for (i=0;i<n;i++)
    {
      s = rhs[i];
      if (i>=1) s -= Loff1[i]*ytmp[i-1];
      if (i>=2) s -= Loff2[i]*ytmp[i-2];
      ytmp[i] = (Ldiag[i]>0.0) ? s/Ldiag[i] : 0.0;
    }
  for (i=n-1;i>=0;i--)
    {
      s = ytmp[i];
      if (i+1<n) s -= Loff1[i+1]*x[i+1];
      if (i+2<n) s -= Loff2[i+2]*x[i+2];
      x[i] = (Ldiag[i]>0.0) ? s/Ldiag[i] : 0.0;
    }
  free(ytmp);
}

// Add lambda*D'D (D = discrete second-difference operator, (n-2) x n) into
// the banded diag/off1/off2 arrays, by direct outer-product accumulation
// over each difference row -- avoids hand-deriving/hard-coding the
// boundary-tapered closed-form band values, which is easy to get subtly
// wrong near the ends of the array.
static void arplsAddSecondDiffPenalty(double lambda,double *diag,double *off1,double *off2,int n)
{
  int k,a,b,cols[3],ca,cb,d;
  double coefs[3] = {1.0,-2.0,1.0};
  double contrib;
  for (k=0;k<n-2;k++)
    {
      cols[0]=k; cols[1]=k+1; cols[2]=k+2;
      for (a=0;a<3;a++)
	for (b=0;b<3;b++)
	  {
	    ca=cols[a]; cb=cols[b];
	    if (ca>=cb)
	      {
		d = ca-cb;
		contrib = lambda*coefs[a]*coefs[b];
		if (d==0) diag[ca]+=contrib;
		else if (d==1) off1[ca]+=contrib;
		else if (d==2) off2[ca]+=contrib;
	      }
	  }
    }
}

// arPLS baseline for one spectrum y[0..n-1]. excludedMask[i]!=0 marks a
// hard-excluded (always weight 0) channel from -excludeFreq/-excludeFile.
// baselineOut[0..n-1] receives the fitted baseline. Returns the number of
// reweighting iterations actually run (for diagnostics).
//
// Recentring note: asymmetric reweighting (by design) only ever downweights
// points ABOVE the current baseline estimate, never points below. Outside
// any real peak this still biases the fit slightly low, because pure
// symmetric noise has points on both sides of its true mean and only the
// upper excursions get suppressed -- confirmed on real data (0407-658-style
// off-line residual mean ~99 Jy/beam, ~0.67 sigma, not zero as a symmetric
// fit would give). After convergence the baseline is shifted by the mean
// residual over the non-excluded channels to remove exactly this bias,
// without touching the fitted shape (the whole point of arPLS over a
// polynomial) -- a standard practical correction for baseline algorithms
// built on one-sided reweighting.
static int arplsBaseline(double *y,int n,int *excludedMask,double lambda,double ratio,int maxit,
			  double *baselineOut)
{
  double *w,*neww,*diag,*off1,*off2,*Ldiag,*Loff1,*Loff2,*rhs,*z;
  int i,iter,ndn;
  double m,s,d,thresh,normdiff,normw;

  w = (double *)malloc(sizeof(double)*n);
  neww = (double *)malloc(sizeof(double)*n);
  diag = (double *)malloc(sizeof(double)*n);
  off1 = (double *)malloc(sizeof(double)*n);
  off2 = (double *)malloc(sizeof(double)*n);
  Ldiag = (double *)malloc(sizeof(double)*n);
  Loff1 = (double *)malloc(sizeof(double)*n);
  Loff2 = (double *)malloc(sizeof(double)*n);
  rhs = (double *)malloc(sizeof(double)*n);
  z = (double *)malloc(sizeof(double)*n);

  for (i=0;i<n;i++)
    w[i] = excludedMask[i] ? 0.0 : 1.0;

  iter=0;
  for (iter=0;iter<maxit;iter++)
    {
      for (i=0;i<n;i++) { diag[i]=w[i]; off1[i]=0.0; off2[i]=0.0; rhs[i]=w[i]*y[i]; }
      arplsAddSecondDiffPenalty(lambda,diag,off1,off2,n);
      arplsBandedCholesky(diag,off1,off2,n,Ldiag,Loff1,Loff2);
      arplsBandedSolve(Ldiag,Loff1,Loff2,rhs,n,z);

      // Asymmetric reweighting (Baek et al. 2015, eq. 8-9): estimate the
      // noise level from residuals BELOW the current baseline only (points
      // above are assumed to be signal/peaks, and must not bias the
      // estimate), then logistic-downweight points far above it.
      m=0.0; s=0.0; ndn=0;
      for (i=0;i<n;i++)
	{
	  if (excludedMask[i]) continue;
	  d = y[i]-z[i];
	  if (d<0.0) { m+=d; ndn++; }
	}
      if (ndn<2) break; // degenerate (e.g. everything sits above the baseline); keep current z
      m/=ndn;
      for (i=0;i<n;i++)
	{
	  if (excludedMask[i]) continue;
	  d = y[i]-z[i];
	  if (d<0.0) s += (d-m)*(d-m);
	}
      s = sqrt(s/ndn);
      if (s<=0.0) break;

      thresh = 2.0*s-m;
      for (i=0;i<n;i++)
	{
	  if (excludedMask[i]) { neww[i]=0.0; continue; }
	  d = y[i]-z[i];
	  neww[i] = 1.0/(1.0+exp(2.0*(d-thresh)/s));
	}

      normdiff=0.0; normw=0.0;
      for (i=0;i<n;i++) { normdiff += (neww[i]-w[i])*(neww[i]-w[i]); normw += w[i]*w[i]; }
      normdiff = sqrt(normdiff); normw = sqrt(normw);
      for (i=0;i<n;i++) w[i]=neww[i];
      if (normw>0.0 && normdiff/normw<ratio) { iter++; break; }
    }

  // Final solve with the converged weights, so the returned baseline
  // actually corresponds to the weights the convergence check accepted
  // (the last in-loop solve used the previous iteration's weights).
  for (i=0;i<n;i++) { diag[i]=w[i]; off1[i]=0.0; off2[i]=0.0; rhs[i]=w[i]*y[i]; }
  arplsAddSecondDiffPenalty(lambda,diag,off1,off2,n);
  arplsBandedCholesky(diag,off1,off2,n,Ldiag,Loff1,Loff2);
  arplsBandedSolve(Ldiag,Loff1,Loff2,rhs,n,z);

  {
    double offset=0.0; int noff=0;
    for (i=0;i<n;i++)
      if (!excludedMask[i]) { offset += y[i]-z[i]; noff++; }
    if (noff>0) offset/=noff;
    for (i=0;i<n;i++) baselineOut[i]=z[i]+offset;
  }

  free(w); free(neww); free(diag); free(off1); free(off2);
  free(Ldiag); free(Loff1); free(Loff2); free(rhs); free(z);
  return iter;
}

// -arpls_residual: independent second pass, applied AFTER whichever -method
// already ran -- refit arPLS to whatever's left in the dump and remove
// that too. Works with every -method, including template (whose fixed
// off-source template can't adapt to real per-dump ripple variation the
// way a fresh arPLS fit on each dump's own residual can) and arpls itself
// (rerunning it on its own residual, if that's ever wanted -- harmless,
// just usually close to a no-op since arPLS already converged). Always a
// full removal: the residual is supposed to be flat, not a continuum
// source in its own right, so -preserveContinuum doesn't apply to this
// pass. Reuses -arpls_lambda/-arpls_ratio/-arpls_maxit -- it's the same
// algorithm, just run a second time on whatever the primary method left
// behind, so no separate tuning knobs.
static void residualArplsPass(float *pol1,float *pol2,double *freqArr,int l,int nchan,
			       float *excludeFreq0,float *excludeFreq1,int nExclude,
			       double lambda,double ratio,int maxit)
{
  double *y1,*y2,*z1,*z2;
  int *excludedMask;
  int k,ii,excluded;
  float freq;

  y1 = (double *)malloc(sizeof(double)*nchan);
  y2 = (double *)malloc(sizeof(double)*nchan);
  z1 = (double *)malloc(sizeof(double)*nchan);
  z2 = (double *)malloc(sizeof(double)*nchan);
  excludedMask = (int *)malloc(sizeof(int)*nchan);

  for (k=0;k<nchan;k++)
    {
      freq = freqArr[k];
      y1[k] = pol1[l*nchan+k];
      y2[k] = pol2[l*nchan+k];
      excluded = 0;
      for (ii=0;ii<nExclude;ii++)
	if (excludeFreq0[ii] < freq && excludeFreq1[ii] >= freq)
	  { excluded = 1; break; }
      excludedMask[k] = excluded;
    }

  arplsBaseline(y1,nchan,excludedMask,lambda,ratio,maxit,z1);
  arplsBaseline(y2,nchan,excludedMask,lambda,ratio,maxit,z2);

  for (k=0;k<nchan;k++)
    {
      pol1[l*nchan+k] -= z1[k];
      pol2[l*nchan+k] -= z2[k];
    }

  free(y1); free(y2); free(z1); free(z2); free(excludedMask);
}

//   multisine -- constant+linear plus a small number of AUTOMATICALLY FOUND
//     sinusoids, via a greedy periodogram search -- find the strongest
//     remaining period in the non-excluded channels, add it, jointly refit
//     (linear least squares: for FIXED periods, amplitude+phase per tone is
//     linear in the sin/cos coefficients), repeat. Stops when a new tone's
//     fractional reduction in off-line residual std falls below
//     -multisine_thresh, or -multisine_n's tone count is reached. Neither a
//     polynomial-family basis (one function, one dominant spatial scale, no
//     matter how orthogonal its basis) nor arpls (one global smoothness
//     prior) can represent MULTI-PERIOD ripple well without either an
//     overfitting-risking high degree/low smoothness, or -- confirmed on
//     real P737 Orion KL 22 GHz data -- just not getting there at all
//     (neither approach reduced the off-line residual by more than ~15%
//     against simultaneous ~8.3, 5.0, 4.2, 3.6, 3.1 MHz components in one
//     25 MHz window). Searching directly for which periods are actually
//     present is more targeted than hoping a single global parameter
//     happens to cover all of them.
//
//     The periodogram step uses the closed-form single-frequency least-
//     squares solution (equivalent to the classic Lomb-Scargle
//     periodogram's power, without needing its unevenly-sampled-data
//     machinery -- our only "unevenness" is the hard-excluded gap, handled
//     here the same way as everywhere else in this file, as a per-channel
//     mask) rather than a full SVD fit per trial frequency, since it runs
//     over a fine frequency grid; the final joint refit (small:
//     2+2*ntones columns) uses plain normal equations with Gauss-Jordan
//     elimination, not TKleastSquares_svd_noErr, because the sinusoid
//     periods found are only known at runtime -- they can't be expressed
//     as a fixed-signature `TKfitPoly`-style basis function the way the
//     four polynomial-family methods are.
//
//   template -- no fit at all: whichever shape-estimate spectrum -timeavg
//     or -edgeavg selected (below) is subtracted from every dump directly.
//     Requires one of -timeavg/-edgeavg (otherwise it's data minus itself).
//     On real P737 data with a highly stable ripple shape across the whole
//     scan, this measured-template approach beat every parametric method
//     above outright (~4 off-line residual std with -edgeavg 15, vs ~7-9
//     for multisine on the same files) -- when the true bandpass really is
//     this repeatable, using the actual measurement beats approximating it.

// Mean/std over the non-excluded channels only.
static double maskedStd(double *resid,int *excludedMask,int n)
{
  double mean=0.0,var=0.0;
  int cnt=0,i;
  for (i=0;i<n;i++)
    if (!excludedMask[i]) { mean+=resid[i]; cnt++; }
  if (cnt<2) return 0.0;
  mean/=cnt;
  for (i=0;i<n;i++)
    if (!excludedMask[i]) var += (resid[i]-mean)*(resid[i]-mean);
  return sqrt(var/(cnt-1));
}

// Design-matrix row [1, x, sin(w1 x), cos(w1 x), sin(w2 x), cos(w2 x), ...]
// for the current set of `nTones` periods.
static void sineDesignRow(double x,double *periods,int nTones,double *row)
{
  int t;
  double omega;
  row[0]=1.0; row[1]=x;
  for (t=0;t<nTones;t++)
    {
      omega = 2.0*M_PI/periods[t];
      row[2+2*t]   = sin(omega*x);
      row[2+2*t+1] = cos(omega*x);
    }
}

// Ordinary least squares of y on the sineDesignRow basis (masked channels
// only), via normal equations (A'A c = A'y) and Gauss-Jordan elimination
// with partial pivoting -- nCoef = 2+2*nTones is at most 2+2*MAX_SINE_TONES,
// small enough that a dense solve is cheap even run once per greedy
// iteration per dump.
static void sineLeastSquares(double *x,double *y,int *excludedMask,int n,
			      double *periods,int nTones,double *coeffsOut)
{
  int nCoef = 2+2*nTones;
  double ATA[2+2*MAX_SINE_TONES][2+2*MAX_SINE_TONES];
  double ATy[2+2*MAX_SINE_TONES];
  double row[2+2*MAX_SINE_TONES];
  int i,a,b,piv;
  double best,d,f,tmp;

  for (a=0;a<nCoef;a++) { ATy[a]=0.0; for (b=0;b<nCoef;b++) ATA[a][b]=0.0; }
  for (i=0;i<n;i++)
    {
      if (excludedMask[i]) continue;
      sineDesignRow(x[i],periods,nTones,row);
      for (a=0;a<nCoef;a++)
	{
	  ATy[a] += row[a]*y[i];
	  for (b=0;b<nCoef;b++) ATA[a][b] += row[a]*row[b];
	}
    }

  for (a=0;a<nCoef;a++)
    {
      piv=a; best=fabs(ATA[a][a]);
      for (b=a+1;b<nCoef;b++)
	if (fabs(ATA[b][a])>best) { best=fabs(ATA[b][a]); piv=b; }
      if (piv!=a)
	{
	  for (b=0;b<nCoef;b++) { tmp=ATA[a][b]; ATA[a][b]=ATA[piv][b]; ATA[piv][b]=tmp; }
	  tmp=ATy[a]; ATy[a]=ATy[piv]; ATy[piv]=tmp;
	}
      d = ATA[a][a];
      if (fabs(d)<1e-30) { coeffsOut[a]=0.0; continue; } // degenerate column; leave at 0
      for (b=0;b<nCoef;b++) ATA[a][b]/=d;
      ATy[a]/=d;
      for (i=0;i<nCoef;i++)
	{
	  if (i==a) continue;
	  f = ATA[i][a];
	  if (f==0.0) continue;
	  for (b=0;b<nCoef;b++) ATA[i][b] -= f*ATA[a][b];
	  ATy[i] -= f*ATy[a];
	}
    }
  for (a=0;a<nCoef;a++) coeffsOut[a]=ATy[a];
}

// Greedy periodogram multi-sinusoid baseline for one spectrum y[0..n-1].
// periodsOut/coeffsOut must have room for MAX_SINE_TONES /
// 2+2*MAX_SINE_TONES entries respectively. Returns the number of tones
// actually kept (<= maxTones).
static int multiSineBaseline(double *x,double *y,int *excludedMask,int n,
			      int maxTones,double minPeriod,double improveThresh,
			      double *periodsOut,double *coeffsOut)
{
  double *resid = (double *)malloc(sizeof(double)*n);
  double bandwidth = fabs(x[n-1]-x[0]);
  double maxPeriod = bandwidth;
  double prevStd,newStd,fmin,fmax,df,f,bestScore,bestPeriod;
  double Sss,Scc,Ssc,Sys,Syc,s,c,det,A,B,score;
  double row[2+2*MAX_SINE_TONES];
  int i,t,c_,nTones=0;

  sineLeastSquares(x,y,excludedMask,n,periodsOut,0,coeffsOut);
  for (i=0;i<n;i++) resid[i] = y[i]-(coeffsOut[0]+coeffsOut[1]*x[i]);
  prevStd = maskedStd(resid,excludedMask,n);

  fmin = 1.0/maxPeriod; fmax = 1.0/minPeriod;
  df = 0.25/bandwidth; // 4x-oversampled DFT-like grid

  for (t=0;t<maxTones;t++)
    {
      bestScore=-1.0; bestPeriod=0.0;
      for (f=fmin; f<=fmax; f+=df)
	{
	  Sss=Scc=Ssc=Sys=Syc=0.0;
	  for (i=0;i<n;i++)
	    {
	      if (excludedMask[i]) continue;
	      s = sin(2.0*M_PI*f*x[i]); c = cos(2.0*M_PI*f*x[i]);
	      Sss+=s*s; Scc+=c*c; Ssc+=s*c;
	      Sys+=resid[i]*s; Syc+=resid[i]*c;
	    }
	  det = Sss*Scc-Ssc*Ssc;
	  if (fabs(det)<1e-30) continue;
	  A = (Sys*Scc-Syc*Ssc)/det;
	  B = (Sss*Syc-Ssc*Sys)/det;
	  score = A*Sys+B*Syc; // reduction in sum-of-squares this tone buys
	  if (score>bestScore) { bestScore=score; bestPeriod=1.0/f; }
	}
      if (bestPeriod<=0.0) break;

      periodsOut[nTones] = bestPeriod;
      sineLeastSquares(x,y,excludedMask,n,periodsOut,nTones+1,coeffsOut);
      for (i=0;i<n;i++)
	{
	  sineDesignRow(x[i],periodsOut,nTones+1,row);
	  resid[i] = y[i];
	  for (c_=0;c_<2+2*(nTones+1);c_++) resid[i] -= row[c_]*coeffsOut[c_];
	}
      newStd = maskedStd(resid,excludedMask,n);

      if (prevStd<=0.0 || (prevStd-newStd)/prevStd < improveThresh)
	break; // this tone didn't help enough -- drop it, stop adding more

      nTones++;
      prevStd = newStd;
    }

  // Refit at the final accepted tone count -- the last loop iteration's
  // `coeffsOut` may belong to a rejected (nTones+1)-tone trial.
  sineLeastSquares(x,y,excludedMask,n,periodsOut,nTones,coeffsOut);

  free(resid);
  return nTones;
}

// Legendre polynomials P_n(x), standard three-term recurrence: P0=1, P1=x,
// n*P_n = (2n-1)*x*P_{n-1} - (n-1)*P_{n-2}.
static void TKfitLegendre(double x,double *v,int m)
{
  int n;
  if (m>0) v[0]=1.0;
  if (m>1) v[1]=x;
  for (n=2;n<m;n++)
    v[n] = ((2*n-1)*x*v[n-1] - (n-1)*v[n-2])/n;
}

// Chebyshev polynomials of the first kind T_n(x): T0=1, T1=x,
// T_n = 2x*T_{n-1} - T_{n-2}.
static void TKfitChebyshev(double x,double *v,int m)
{
  int n;
  if (m>0) v[0]=1.0;
  if (m>1) v[1]=x;
  for (n=2;n<m;n++)
    v[n] = 2.0*x*v[n-1] - v[n-2];
}

// Hermite polynomials, physicist's convention (matches astropy's Hermite1D):
// H0=1, H1=2x, H_n = 2x*H_{n-1} - 2(n-1)*H_{n-2}.
static void TKfitHermite(double x,double *v,int m)
{
  int n;
  if (m>0) v[0]=1.0;
  if (m>1) v[1]=2.0*x;
  for (n=2;n<m;n++)
    v[n] = 2.0*x*v[n-1] - 2.0*(n-1)*v[n-2];
}

static int doubleCompare(const void *a,const void *b)
{
  double da = *(const double *)a, db = *(const double *)b;
  return (da>db) - (da<db);
}

// Time-averaged (sliding-window) spectrum for baseline FITTING purposes only
// -- the estimated ripple/continuum shape is instrumental and stable over
// many consecutive dumps, unlike the source flux itself (which varies with
// telescope pointing across a raster scan and must not be smoothed away).
// Unlike livedata pksbandpass's COMPACT/EXTENDED windows (pksbandpass.cc),
// this does not need field-name/position on-off masking: the frequency
// exclusion mask (-excludeFreq) already separates line-affected channels
// from line-free ones at every single dump regardless of where the beam is
// pointed, so a plain symmetric time window over ALL nearby dumps is safe
// for the (always line-free) baseline-fit channels. halfwidth=0 reproduces
// the un-windowed single-dump spectrum exactly (the default, when -timeavg
// is not given).
static void timeAvgSpectrum(float *pol,int ndump,int nchan,int l,int halfwidth,int useMedian,double *out)
{
  int k,d,lo,hi,n;
  double *buf;
  if (halfwidth<=0)
    {
      for (k=0;k<nchan;k++) out[k] = pol[l*nchan+k];
      return;
    }
  lo = l-halfwidth; if (lo<0) lo=0;
  hi = l+halfwidth; if (hi>ndump-1) hi=ndump-1;
  n = hi-lo+1;
  buf = (double *)malloc(sizeof(double)*n);
  for (k=0;k<nchan;k++)
    {
      for (d=lo;d<=hi;d++) buf[d-lo] = pol[d*nchan+k];
      if (useMedian)
	{
	  qsort(buf,n,sizeof(double),doubleCompare);
	  out[k] = (n%2) ? buf[n/2] : 0.5*(buf[n/2-1]+buf[n/2]);
	}
      else
	{
	  double s=0.0;
	  for (d=0;d<n;d++) s+=buf[d];
	  out[k] = s/n;
	}
    }
  free(buf);
}

// -edgeavg N: MEDIAN/MEAN spectrum from just the first N and last N dumps of
// the scan (one shared result, like -timeavg all, but built from ONLY the
// presumed off-source dumps at each end of an OTF raster row instead of the
// whole scan). Unlike -timeavg all, this doesn't risk averaging a
// continuum source's own on-source flux into what gets treated as
// "baseline" and subtracted away -- -preserveContinuum can't make that
// distinction either, since it only sees spectral shape, not which dumps
// were actually pointed at the source. N is clamped to ndump/2 so the two
// windows never overlap.
static void edgeAvgSpectrum(float *pol,int ndump,int nchan,int nEdge,int useMedian,double *out)
{
  int k,d,n;
  double *buf;
  if (nEdge > ndump/2) nEdge = ndump/2;
  if (nEdge<=0)
    {
      for (k=0;k<nchan;k++) out[k] = pol[k];
      return;
    }
  n = 2*nEdge;
  buf = (double *)malloc(sizeof(double)*n);
  for (k=0;k<nchan;k++)
    {
      for (d=0;d<nEdge;d++) buf[d] = pol[d*nchan+k];
      for (d=0;d<nEdge;d++) buf[nEdge+d] = pol[(ndump-nEdge+d)*nchan+k];
      if (useMedian)
	{
	  qsort(buf,n,sizeof(double),doubleCompare);
	  out[k] = (n%2) ? buf[n/2] : 0.5*(buf[n/2-1]+buf[n/2]);
	}
      else
	{
	  double s=0.0;
	  for (d=0;d<n;d++) s+=buf[d];
	  out[k] = s/n;
	}
    }
  free(buf);
}

int help()
{
  printf("-e <str>        Set the file extension\n");
  printf("-method <str>   REQUIRED. Baseline method -- exactly one of the following, fully\n");
  printf("                independent of -timeavg/-edgeavg (those pick WHICH spectrum gets\n");
  printf("                fit/subtracted; -method picks HOW). No default: e.g. -edgeavg N\n");
  printf("                alone, with no -method, would otherwise silently fall back to a\n");
  printf("                near-useless constant (-nfit 1 polynomial) fit instead of doing\n");
  printf("                anything with the rest of the edge-averaged spectrum's shape.\n");
  printf("\n");
  printf("                polynomial, chebyshev, legendre, hermite\n");
  printf("                  One of four polynomial-family bases, coefficient count set by\n");
  printf("                  -nfit. polynomial is a plain power series (freq-fc)^0..nfit-1 --\n");
  printf("                  the original, only, behaviour of this tool before -method existed\n");
  printf("                  (now must be requested explicitly, like every other method). The\n");
  printf("                  other three are orthogonal on [-1,1] (channel offset normalized by the\n");
  printf("                  band's half-bandwidth before evaluating), so higher -nfit stays\n");
  printf("                  well-conditioned where polynomial would not. Matches the model\n");
  printf("                  choices offered by dysh's Spectrum.baseline()\n");
  printf("                  (https://dysh.readthedocs.io). None of these four can represent\n");
  printf("                  MULTI-PERIOD ripple (several superimposed standing-wave periods at\n");
  printf("                  once) without an overfitting-risking high degree -- use arpls or\n");
  printf("                  multisine instead.\n");
  printf("\n");
  printf("                arpls\n");
  printf("                  Asymmetrically reweighted penalized least squares (Baek et al.\n");
  printf("                  2015): a smooth non-parametric curve that automatically\n");
  printf("                  downweights points above itself (peaks/lines) each iteration --\n");
  printf("                  follows multi-period ripple no single polynomial family can.\n");
  printf("                  Tuned by -arpls_lambda/-arpls_ratio/-arpls_maxit. -nfit is unused.\n");
  printf("\n");
  printf("                multisine\n");
  printf("                  Constant+linear plus up to -multisine_n automatically-found\n");
  printf("                  sinusoids (greedy periodogram search: find the strongest\n");
  printf("                  remaining period in the non-excluded channels, add it, jointly\n");
  printf("                  refit all periods found so far, repeat; stops early once a new\n");
  printf("                  tone's improvement falls below -multisine_thresh). For MULTI-\n");
  printf("                  PERIOD ripple where neither a polynomial-family basis nor arpls\n");
  printf("                  found a good fit (confirmed on real P737 Orion KL 22 GHz data:\n");
  printf("                  simultaneous ~8.3, 5.0, 4.2, 3.6, 3.1 MHz components neither\n");
  printf("                  reduced by more than ~15%%): searching directly for the periods\n");
  printf("                  present, rather than hoping a single smoothness/degree parameter\n");
  printf("                  happens to cover all of them, is more targeted.\n");
  printf("\n");
  printf("                template\n");
  printf("                  No fit at all: whichever shape-estimate spectrum -timeavg/\n");
  printf("                  -edgeavg selected is subtracted from every dump directly, scaled\n");
  printf("                  by a single fixed amplitude of 1 unless -templateScale is given.\n");
  printf("                  Requires one of -timeavg/-edgeavg (otherwise it's data minus\n");
  printf("                  itself -- an error, not a silent no-op). -preserveContinuum is\n");
  printf("                  meaningless here (no continuum/ripple split to keep) and is\n");
  printf("                  ignored with a warning. On real P737 data with a highly stable\n");
  printf("                  ripple shape across the whole scan, this beat every parametric\n");
  printf("                  method above outright (~4 off-line residual std with -edgeavg 15,\n");
  printf("                  vs ~7-9 for multisine on the same files) -- when the true bandpass\n");
  printf("                  really is this repeatable, using the actual measurement beats\n");
  printf("                  approximating it.\n");
  printf("\n");
  printf("-templateScale  For -method template only: instead of subtracting the shape\n");
  printf("                estimate as-is, fit one multiplicative amplitude per dump per\n");
  printf("                polarisation by least squares (over non-excluded channels) before\n");
  printf("                subtracting scale*template. Motivated by Higgins et al. 2021 (A&A\n");
  printf("                652 A77, Sec 3.2): their upGREAT [CII] electronic standing wave has\n");
  printf("                a stable SHAPE but an AMPLITUDE that scales with the source's total\n");
  printf("                power through the receiver, so they fit a scale factor per spectrum\n");
  printf("                against a catalog of template shapes rather than subtracting a fixed\n");
  printf("                template as-is. Same idea here, with the single -edgeavg/-timeavg\n");
  printf("                template standing in for their catalog. Needs -excludeFreq to keep\n");
  printf("                the line out of the amplitude fit -- see warning if omitted.\n");
  printf("-nfit <integer> Number of coefficients for -method polynomial/chebyshev/legendre/\n");
  printf("                hermite. Unused otherwise.\n");
  printf("-arpls_lambda <float>  arPLS smoothness parameter (bigger = smoother/stiffer\n");
  printf("                baseline, in units of the discrete second-derivative penalty over\n");
  printf("                channel index -- NOT physical frequency). Default 1e6. Tune per\n");
  printf("                band: too small tracks noise/the line itself, too large can't\n");
  printf("                follow real ripple. Unused unless -method arpls.\n");
  printf("-arpls_ratio <float>   arPLS convergence threshold on the relative change of the\n");
  printf("                weight vector between iterations. Default 0.001.\n");
  printf("-arpls_maxit <integer> Maximum arPLS reweighting iterations. Default 30.\n");
  printf("-arpls_residual        Independent second pass: after -method's baseline has\n");
  printf("                already been subtracted, fit arPLS AGAIN to whatever's left and\n");
  printf("                remove that too. Works with every -method, including template\n");
  printf("                (whose fixed off-source template can't adapt to real per-dump\n");
  printf("                ripple variation the way a fresh arPLS fit on each dump's own\n");
  printf("                residual can) and arpls itself (rerunning on its own residual --\n");
  printf("                harmless, usually near a no-op since it already converged).\n");
  printf("                Always a full removal (the residual is supposed to be flat, not\n");
  printf("                a continuum source in its own right, so -preserveContinuum\n");
  printf("                doesn't apply to this pass). Reuses -arpls_lambda/-arpls_ratio/\n");
  printf("                -arpls_maxit -- same algorithm, just run a second time.\n");
  printf("-multisine_n <integer> Max sinusoid tones for -method multisine. Default 8.\n");
  printf("-multisine_minchan <integer> Shortest period to search for, in channels.\n");
  printf("                Default 8 -- shorter risks the periodogram search locking onto\n");
  printf("                channel-to-channel noise rather than real ripple.\n");
  printf("-multisine_thresh <float>    Minimum fractional reduction in off-line residual\n");
  printf("                std a new tone must achieve to be kept. Default 0.05 (5%%).\n");
  printf("-excludeFreq <f0> <f1> When fitting the baseline ignore frequencies between f0 and f1.\n");
  printf("                May be given multiple times: the mask is the union of all regions\n");
  printf("                (livedata pksbandpass supported N masked channel ranges; use one\n");
  printf("                region per emission line/RFI feature).\n");
  printf("-excludeFile <path>    Read exclusion regions from a file of \"f0 f1\" pairs, one\n");
  printf("                per line (same format as sdhdf_processBWS's cleanRegions.dat).\n");
  printf("                Combined with any -excludeFreq regions.\n");
  printf("-preserveContinuum Keep the constant + linear (degree 0-1) component of the fitted\n");
  printf("                baseline in place; only subtract the degree>=2 terms. Matches\n");
  printf("                livedata pksbandpass's \"continuum\" option -- use this instead\n");
  printf("                of the default (which removes the whole fit, including the\n");
  printf("                continuum level) when the source itself is a continuum source\n");
  printf("                you want to keep, e.g. fitting out bandpass ripple around an\n");
  printf("                absorption line without flattening the calibrator's flux.\n");
  printf("-timeavg <integer>     Estimate the baseline shape from a MEDIAN/MEAN across this\n");
  printf("                many consecutive dumps centred on the one being corrected\n");
  printf("                (livedata pksbandpass's COMPACT sliding-window bandpass estimator,\n");
  printf("                ported for a source model with no on/off distinction: the\n");
  printf("                frequency exclusion mask already keeps line-free channels\n");
  printf("                line-free at every dump regardless of telescope pointing, so no\n");
  printf("                position metadata is needed to build the window safely).\n");
  printf("                Truncated (not padded) at the start/end of the scan. The baseline\n");
  printf("                is still SUBTRACTED from each dump's own (unaveraged) data -- only\n");
  printf("                the shape ESTIMATE is smoothed, real per-dump signal is never\n");
  printf("                touched. Default 0 (disabled -- fit each dump independently, the\n");
  printf("                original behaviour). -timeavg all fits ONE baseline model from the\n");
  printf("                MEDIAN/MEAN spectrum over the WHOLE scan instead of a sliding\n");
  printf("                window, and reuses it for every dump (still subtracted from each\n");
  printf("                dump's own unaveraged data).\n");
  printf("-timeavg_stat <MEDIAN|MEAN> Statistic for -timeavg. Default MEDIAN (robust to\n");
  printf("                RFI/glitches in the window, matching pksbandpass's usual choice).\n");
  printf("-edgeavg <integer>     Like -timeavg all (one shared baseline model for the whole\n");
  printf("                scan), but the shape estimate is a MEDIAN/MEAN (see -timeavg_stat)\n");
  printf("                over only the first N and last N dumps of an OTF raster row --\n");
  printf("                the presumed off-source ends -- instead of every dump. Avoids\n");
  printf("                -timeavg all's risk of averaging a continuum source's own\n");
  printf("                on-source flux into what gets treated as baseline and subtracted\n");
  printf("                away; -preserveContinuum can't make that distinction either, since\n");
  printf("                it only sees spectral shape, not which dumps were on-source. N is\n");
  printf("                clamped to ndump/2. Takes priority over -timeavg if both given.\n");
  exit(1);
}


int main(int argc,char *argv[])
{
  int        i,j,k,l,ii,kk,startCoeff;
  char       fname[MAX_FILES][64];
  sdhdf_fileStruct *inFile,*outFile;
  int inFiles;
  int        idump,iband,ibeam;
  double *baselineX,*baselineY1,*baselineY2;
  float *outArr;
  float freq;
  int nBaseline;
  int nfit = 1;
  int preserveContinuum = 0;
  char method[32] = "";
  void (*basisFn)(double,double *,int) = TKfitPoly;
  int normalizeDomain = 0;
  double halfBW;
  double arplsLambda = 1e6;
  double arplsRatio = 1e-3;
  int arplsMaxit = 30;
  int fitResidualArpls = 0;
  // arPLS working arrays (allocated once nchan is known, per band)
  double *arplsY1,*arplsY2,*arplsZ1,*arplsZ2,*arplsX;
  int *arplsExcluded;
  double lineParams1[16],lineParams2[16];
  int multiSineMaxTones = 8;
  int multiSineMinChan = 8;
  double multiSineThresh = 0.05;
  // multi-sine working arrays (allocated once nchan is known, per band)
  double *msY1,*msY2,*msX;
  int *msExcluded;
  double msPeriods1[MAX_SINE_TONES],msPeriods2[MAX_SINE_TONES];
  double msCoeffs1[2+2*MAX_SINE_TONES],msCoeffs2[2+2*MAX_SINE_TONES];
  double params1[16],params2[16],v[16];
  float excludeFreq0[MAX_EXCLUDE],excludeFreq1[MAX_EXCLUDE];
  int nExclude=0;
  int excluded;
  double fc,xval;
  char oname[1024]="baseline.hdf";
  float val1,val2;
  int nchan,npol,ndump;
  char ext[1024]="baseline";
  char args[MAX_ARGLEN]="";
  int timeAvgWindow = 0;
  int timeAvgWholeScan = 0;
  int timeAvgUseMedian = 1;
  int edgeAvgN = 0;
  int templateScale = 0;
  double *fitY1,*fitY2; // per-dump spectrum actually fed to the baseline fit
                          // (== the raw dump when -timeavg is off)
  // Defaults
  idump = iband = ibeam = 0;

  if (!(inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >inFile<\n");
      exit(1);
    }
  sdhdf_initialiseFile(inFile);
    if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for the output file\n");
      exit(1);
    }
  sdhdf_initialiseFile(outFile);

  sdhdf_storeArguments(args, MAX_ARGLEN, argc, argv);

  inFiles=0;
  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-e")==0)
	strcpy(ext,argv[++i]);
      else if (strcmp(argv[i],"-nfit")==0)
	sscanf(argv[++i],"%d",&nfit);
      else if (strcmp(argv[i],"-method")==0)
	strcpy(method,argv[++i]);
      else if (strcmp(argv[i],"-arpls_lambda")==0)
	sscanf(argv[++i],"%lf",&arplsLambda);
      else if (strcmp(argv[i],"-arpls_ratio")==0)
	sscanf(argv[++i],"%lf",&arplsRatio);
      else if (strcmp(argv[i],"-arpls_maxit")==0)
	sscanf(argv[++i],"%d",&arplsMaxit);
      else if (strcmp(argv[i],"-arpls_residual")==0)
	fitResidualArpls = 1;
      else if (strcmp(argv[i],"-multisine_n")==0)
	sscanf(argv[++i],"%d",&multiSineMaxTones);
      else if (strcmp(argv[i],"-multisine_minchan")==0)
	sscanf(argv[++i],"%d",&multiSineMinChan);
      else if (strcmp(argv[i],"-multisine_thresh")==0)
	sscanf(argv[++i],"%lf",&multiSineThresh);
      else if (strcmp(argv[i],"-h")==0)
	help();
      else if (strcmp(argv[i],"-excludeFreq")==0)
	{
	  if (nExclude == MAX_EXCLUDE)
	    { printf("ERROR: too many exclusion regions (max %d)\n",MAX_EXCLUDE); exit(1); }
	  sscanf(argv[++i],"%f",&excludeFreq0[nExclude]);
	  sscanf(argv[++i],"%f",&excludeFreq1[nExclude]);
	  nExclude++;
	}
      else if (strcmp(argv[i],"-excludeFile")==0)
	{
	  int nFromFile=0;
	  loadBaselineRegions(argv[++i],excludeFreq0+nExclude,excludeFreq1+nExclude,&nFromFile);
	  nExclude += nFromFile;
	  if (nExclude > MAX_EXCLUDE)
	    { printf("ERROR: too many exclusion regions (max %d)\n",MAX_EXCLUDE); exit(1); }
	}
      else if (strcmp(argv[i],"-preserveContinuum")==0)
	preserveContinuum = 1;
      else if (strcmp(argv[i],"-templateScale")==0)
	templateScale = 1;
      else if (strcmp(argv[i],"-timeavg")==0)
	{
	  i++;
	  if (strcasecmp(argv[i],"all")==0) timeAvgWholeScan = 1;
	  else sscanf(argv[i],"%d",&timeAvgWindow);
	}
      else if (strcmp(argv[i],"-edgeavg")==0)
	sscanf(argv[++i],"%d",&edgeAvgN);
      else if (strcmp(argv[i],"-timeavg_stat")==0)
	{
	  i++;
	  if (strcasecmp(argv[i],"MEAN")==0) timeAvgUseMedian=0;
	  else if (strcasecmp(argv[i],"MEDIAN")==0) timeAvgUseMedian=1;
	  else { printf("ERROR: -timeavg_stat must be MEDIAN or MEAN, got: %s\n",argv[i]); exit(1); }
	}
      else
	strcpy(fname[inFiles++],argv[i]);
    }

  if (method[0]=='\0')
    {
      printf("ERROR: -method is required (one of polynomial, chebyshev, legendre, hermite,\n"
	     "arpls, multisine, template) -- no default, so e.g. -edgeavg N alone can't\n"
	     "silently fall back to a near-useless constant (-nfit 1) fit.\n");
      exit(1);
    }
  if (strcasecmp(method,"polynomial")==0) { basisFn=TKfitPoly; normalizeDomain=0; }
  else if (strcasecmp(method,"chebyshev")==0) { basisFn=TKfitChebyshev; normalizeDomain=1; }
  else if (strcasecmp(method,"legendre")==0) { basisFn=TKfitLegendre; normalizeDomain=1; }
  else if (strcasecmp(method,"hermite")==0) { basisFn=TKfitHermite; normalizeDomain=1; }
  else if (strcasecmp(method,"arpls")==0) { /* dispatched per-dump below */ }
  else if (strcasecmp(method,"multisine")==0) { /* dispatched per-dump below */ }
  else if (strcasecmp(method,"template")==0)
    {
      if (!timeAvgWholeScan && timeAvgWindow<=0 && edgeAvgN<=0)
	{
	  printf("ERROR: -method template subtracts whichever shape-estimate spectrum\n"
		 "-timeavg/-edgeavg selected -- with neither given it would just subtract\n"
		 "each dump from itself. Add -timeavg all, -timeavg N, or -edgeavg N.\n");
	  exit(1);
	}
      if (preserveContinuum)
	printf("WARNING: -preserveContinuum has no effect with -method template (no continuum/ripple split to keep)\n");
      if (timeAvgWindow>0 && !timeAvgWholeScan && edgeAvgN<=0)
	printf("WARNING: -method template with a SLIDING -timeavg N (not \"all\") centres the\n"
	       "shape estimate on each dump individually -- near an on-source peak, real\n"
	       "line flux from neighbouring on-source dumps leaks into that dump's own\n"
	       "\"baseline\" and gets subtracted back out (confirmed on real data: ~70%%\n"
	       "of true line amplitude lost). template never applies -excludeFreq to the\n"
	       "subtraction itself (there's no fit to exclude channels from), unlike every\n"
	       "other -method -- excludeFreq only matters here if -templateScale is also\n"
	       "given (see below). Use -edgeavg N (fixed off-source dumps) or -timeavg all\n"
	       "instead.\n");
      if (templateScale && nExclude==0)
	printf("WARNING: -templateScale fits the template's amplitude by least squares\n"
	       "against each dump's own spectrum -- with no -excludeFreq the line itself\n"
	       "pulls the fitted scale away from the true ripple-only value. Add\n"
	       "-excludeFreq to protect it.\n");
    }
  else
    {
      printf("ERROR: -method must be one of polynomial, chebyshev, legendre, hermite, arpls,\n"
	     "multisine, template (got: %s)\n",method);
      exit(1);
    }

  for (i=0;i<inFiles;i++)
    {
      printf("Processing file: %s\n",fname[i]);
      sdhdf_initialiseFile(inFile);
      sdhdf_initialiseFile(outFile);
      sdhdf_formOutputFilename(fname[i],ext,oname);
      sdhdf_openFile(fname[i],inFile,1);
      sdhdf_openFile(oname,outFile,3);

      sdhdf_loadMetaData(inFile);
     for (j=0;j<inFile->beam[ibeam].nBand;j++)
       sdhdf_loadBandData(inFile,ibeam,j,1);

     /* Previously this tool never called addHistory/writeHistory at all -
      * relied entirely on copyRemainder(), which only copies the input's
      * existing history verbatim (no entry recording that fitBaseline
      * itself ran). Write the real entry first, same
      * write-then-copyRemainder pattern as sdhdf_modify.c (empirically
      * confirmed safe - copyRemainder's "/metadata" branch doesn't
      * clobber a history entry already written to outFile). */
     sdhdf_addHistory(inFile->history,inFile->nHistory,"sdhdf_fitBaseline",
                       "INSPECTA software for baseline fitting",args);
     inFile->nHistory++;
     sdhdf_writeHistory(outFile,inFile->history,inFile->nHistory);

     sdhdf_copyRemainder(inFile,outFile,0);
     // Now do the modelling
     // Process each band
      for (j=0;j<inFile->beam[ibeam].nBand;j++)
      {
	  printf("Processing band: %d\n",j);
	  nchan = inFile->beam[ibeam].bandHeader[j].nchan;

	  ndump = inFile->beam[ibeam].bandHeader[j].ndump;
	  fitY1 = (double *)malloc(sizeof(double)*nchan);
	  fitY2 = (double *)malloc(sizeof(double)*nchan);
	  if (strcasecmp(method,"arpls")==0)
	    {
	      arplsY1 = (double *)malloc(sizeof(double)*nchan);
	      arplsY2 = (double *)malloc(sizeof(double)*nchan);
	      arplsZ1 = (double *)malloc(sizeof(double)*nchan);
	      arplsZ2 = (double *)malloc(sizeof(double)*nchan);
	      arplsX  = (double *)malloc(sizeof(double)*nchan);
	      arplsExcluded = (int *)malloc(sizeof(int)*nchan);
	    }
	  if (strcasecmp(method,"multisine")==0)
	    {
	      msY1 = (double *)malloc(sizeof(double)*nchan);
	      msY2 = (double *)malloc(sizeof(double)*nchan);
	      msX  = (double *)malloc(sizeof(double)*nchan);
	      msExcluded = (int *)malloc(sizeof(int)*nchan);
	    }

	  // Half-bandwidth for the orthogonal (-method chebyshev/legendre/
	  // hermite) families' domain normalization -- see header note.
	  // Guard the degenerate single-channel case.
	  halfBW = 0.5*(inFile->beam[ibeam].bandData[j].astro_data.freq[nchan-1]-inFile->beam[ibeam].bandData[j].astro_data.freq[0]);
	  if (halfBW==0.0) halfBW = 1.0;

	  // -timeavg all / -edgeavg N: one baseline MODEL for the whole scan,
	  // fit once here, then reused (in the dump loop below) for every
	  // dump's fit -- as opposed to plain -timeavg N's per-dump sliding
	  // window (a different fit centred on each dump). -edgeavg takes
	  // priority if both are given. Either way the baseline is still
	  // SUBTRACTED from each dump's own unaveraged data, never the
	  // averaged one.
	  if (edgeAvgN > 0)
	    {
	      edgeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol1,ndump,nchan,
			       edgeAvgN,timeAvgUseMedian,fitY1);
	      edgeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol2,ndump,nchan,
			       edgeAvgN,timeAvgUseMedian,fitY2);
	    }
	  else if (timeAvgWholeScan)
	    {
	      timeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol1,ndump,nchan,0,
			       ndump,timeAvgUseMedian,fitY1);
	      timeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol2,ndump,nchan,0,
			       ndump,timeAvgUseMedian,fitY2);
	    }

	  // Process each dump
	  for (l=0;l<inFile->beam[ibeam].bandHeader[j].ndump;l++)
	    {
	      fc = 0.5*(inFile->beam[ibeam].bandData[j].astro_data.freq[0]+inFile->beam[ibeam].bandData[j].astro_data.freq[inFile->beam[ibeam].bandHeader[j].nchan-1]);

	      // Spectrum the baseline is FIT to -- the raw dump itself, or (with
	      // -timeavg N) a windowed MEDIAN/MEAN across nearby dumps, or (with
	      // -timeavg all / -edgeavg N) the whole-scan/edge-only spectrum
	      // computed once above -- for a less noisy shape estimate. The
	      // baseline is still SUBTRACTED from the real per-dump data below,
	      // regardless of which was used to fit it.
	      if (edgeAvgN<=0 && !timeAvgWholeScan)
		{
		  timeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol1,ndump,nchan,l,
				   timeAvgWindow/2,timeAvgUseMedian,fitY1);
		  timeAvgSpectrum(inFile->beam[ibeam].bandData[j].astro_data.pol2,ndump,nchan,l,
				   timeAvgWindow/2,timeAvgUseMedian,fitY2);
		}

	      if (strcasecmp(method,"template")==0)
		{
		  // fitY1/fitY2 (the -timeavg/-edgeavg shape estimate, guaranteed
		  // non-degenerate by the startup check above) is subtracted directly,
		  // channel for channel -- scaled by a per-dump least-squares amplitude
		  // (Higgins et al. 2021, A&A 652 A77, Sec 3.2: their upGREAT [CII]
		  // electronic standing wave uses the same fixed-shape/scaled-amplitude
		  // split) if -templateScale is given, else scale is fixed at 1 (the
		  // original behaviour).
		  double scale1=1.0,scale2=1.0;
		  if (templateScale)
		    {
		      double num1=0,den1=0,num2=0,den2=0;
		      for (k=0;k<nchan;k++)
			{
			  freq = inFile->beam[ibeam].bandData[j].astro_data.freq[k];
			  excluded = 0;
			  for (ii=0;ii<nExclude;ii++)
			    if (excludeFreq0[ii] < freq && excludeFreq1[ii] >= freq)
			      { excluded = 1; break; }
			  if (excluded) continue;
			  val1 = inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k];
			  val2 = inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k];
			  num1 += val1*fitY1[k]; den1 += fitY1[k]*fitY1[k];
			  num2 += val2*fitY2[k]; den2 += fitY2[k]*fitY2[k];
			}
		      if (den1>0) scale1 = num1/den1;
		      if (den2>0) scale2 = num2/den2;
		    }
		  for (k=0;k<nchan;k++)
		    {
		      inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k] -= scale1*fitY1[k];
		      inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k] -= scale2*fitY2[k];
		    }
		  if (fitResidualArpls)
		    residualArplsPass(inFile->beam[ibeam].bandData[j].astro_data.pol1,
				       inFile->beam[ibeam].bandData[j].astro_data.pol2,
				       inFile->beam[ibeam].bandData[j].astro_data.freq,
				       l,nchan,excludeFreq0,excludeFreq1,nExclude,
				       arplsLambda,arplsRatio,arplsMaxit);
		  continue; // skip every other method path below for this dump
		}

	      if (strcasecmp(method,"multisine")==0)
		{
		  int nTones1,nTones2,nExc=0;
		  for (k=0;k<nchan;k++)
		    {
		      freq = inFile->beam[ibeam].bandData[j].astro_data.freq[k];
		      msX[k] = freq-fc;
		      msY1[k] = fitY1[k];
		      msY2[k] = fitY2[k];
		      excluded = 0;
		      for (ii=0;ii<nExclude;ii++)
			if (excludeFreq0[ii] < freq && excludeFreq1[ii] >= freq)
			  { excluded = 1; break; }
		      msExcluded[k] = excluded;
		      if (excluded) nExc++;
		    }
		  {
		    double minPeriod = multiSineMinChan * fabs(inFile->beam[ibeam].bandData[j].astro_data.freq[1]-inFile->beam[ibeam].bandData[j].astro_data.freq[0]);
		    nTones1 = multiSineBaseline(msX,msY1,msExcluded,nchan,multiSineMaxTones,minPeriod,multiSineThresh,msPeriods1,msCoeffs1);
		    nTones2 = multiSineBaseline(msX,msY2,msExcluded,nchan,multiSineMaxTones,minPeriod,multiSineThresh,msPeriods2,msCoeffs2);
		  }
		  if (l==0)
		    {
		      printf("multisine: dump 0, %d/%d channels hard-excluded, %d/%d tones kept (pol1/pol2)\n",
			     nExc,nchan,nTones1,nTones2);
		      printf("  pol1 periods (MHz):"); for (k=0;k<nTones1;k++) printf(" %.3f",msPeriods1[k]); printf("\n");
		      printf("  pol2 periods (MHz):"); for (k=0;k<nTones2;k++) printf(" %.3f",msPeriods2[k]); printf("\n");
		    }

		  for (k=0;k<nchan;k++)
		    {
		      double row1[2+2*MAX_SINE_TONES],row2[2+2*MAX_SINE_TONES];
		      double val1=0.0,val2=0.0;
		      int c_,startc;
		      sineDesignRow(msX[k],msPeriods1,nTones1,row1);
		      sineDesignRow(msX[k],msPeriods2,nTones2,row2);
		      startc = preserveContinuum ? 2 : 0;
		      for (c_=startc;c_<2+2*nTones1;c_++) val1 += row1[c_]*msCoeffs1[c_];
		      for (c_=startc;c_<2+2*nTones2;c_++) val2 += row2[c_]*msCoeffs2[c_];
		      inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k] -= val1;
		      inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k] -= val2;
		    }
		  if (fitResidualArpls)
		    residualArplsPass(inFile->beam[ibeam].bandData[j].astro_data.pol1,
				       inFile->beam[ibeam].bandData[j].astro_data.pol2,
				       inFile->beam[ibeam].bandData[j].astro_data.freq,
				       l,nchan,excludeFreq0,excludeFreq1,nExclude,
				       arplsLambda,arplsRatio,arplsMaxit);
		  continue; // skip every other method path below for this dump
		}

	      if (strcasecmp(method,"arpls")==0)
		{
		  int nIter1,nIter2,nExc=0;
		  for (k=0;k<nchan;k++)
		    {
		      freq = inFile->beam[ibeam].bandData[j].astro_data.freq[k];
		      arplsX[k] = freq-fc;
		      arplsY1[k] = fitY1[k];
		      arplsY2[k] = fitY2[k];
		      excluded = 0;
		      for (ii=0;ii<nExclude;ii++)
			if (excludeFreq0[ii] < freq && excludeFreq1[ii] >= freq)
			  { excluded = 1; break; }
		      arplsExcluded[k] = excluded;
		      if (excluded) nExc++;
		    }
		  nIter1 = arplsBaseline(arplsY1,nchan,arplsExcluded,arplsLambda,arplsRatio,arplsMaxit,arplsZ1);
		  nIter2 = arplsBaseline(arplsY2,nchan,arplsExcluded,arplsLambda,arplsRatio,arplsMaxit,arplsZ2);
		  if (l==0)
		    printf("arPLS: dump 0, %d/%d channels hard-excluded, converged in %d/%d iterations (pol1/pol2)\n",
			   nExc,nchan,nIter1,nIter2);

		  if (preserveContinuum)
		    {
		      // Keep the baseline's own linear trend in place: fit a
		      // straight line to the fitted baseline z itself and
		      // subtract only (z - line), the curved/ripple part.
		      TKleastSquares_svd_noErr(arplsX,arplsZ1,nchan,lineParams1,2,TKfitPoly);
		      TKleastSquares_svd_noErr(arplsX,arplsZ2,nchan,lineParams2,2,TKfitPoly);
		      for (k=0;k<nchan;k++)
			{
			  double lineVal1,lineVal2;
			  TKfitPoly(arplsX[k],v,2);
			  lineVal1 = v[0]*lineParams1[0]+v[1]*lineParams1[1];
			  lineVal2 = v[0]*lineParams2[0]+v[1]*lineParams2[1];
			  inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k] -= (arplsZ1[k]-lineVal1);
			  inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k] -= (arplsZ2[k]-lineVal2);
			}
		    }
		  else
		    {
		      for (k=0;k<nchan;k++)
			{
			  inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k] -= arplsZ1[k];
			  inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k] -= arplsZ2[k];
			}
		    }
		  if (fitResidualArpls)
		    residualArplsPass(inFile->beam[ibeam].bandData[j].astro_data.pol1,
				       inFile->beam[ibeam].bandData[j].astro_data.pol2,
				       inFile->beam[ibeam].bandData[j].astro_data.freq,
				       l,nchan,excludeFreq0,excludeFreq1,nExclude,
				       arplsLambda,arplsRatio,arplsMaxit);
		  continue; // this dump is done -- the polynomial-family path below is the fallthrough default
		}

	      baselineX = (double *)malloc(sizeof(double)*nchan);
	      baselineY1 = (double *)malloc(sizeof(double)*nchan);
	      baselineY2 = (double *)malloc(sizeof(double)*nchan);
	      nBaseline=0;
	      for (k=0;k<nchan;k++)
		{
		  val1 = fitY1[k];
		  val2 = fitY2[k];
		  freq = inFile->beam[ibeam].bandData[j].astro_data.freq[k];
		  excluded = 0;
		  for (ii=0;ii<nExclude;ii++)
		    {
		      if (excludeFreq0[ii] < freq && excludeFreq1[ii] >= freq)
			{ excluded = 1; break; }
		    }
		  if (!excluded)
		    {
		      xval = normalizeDomain ? (freq-fc)/halfBW : (freq-fc);
		      baselineX[nBaseline] = xval;
		      baselineY1[nBaseline] = val1;
		      baselineY2[nBaseline] = val2;
		      nBaseline++;
		    }
		}
	      printf("Number of channels used to form the baseline: %d\n",nBaseline);

	      TKleastSquares_svd_noErr(baselineX,baselineY1,nBaseline,params1,nfit,basisFn);
	      TKleastSquares_svd_noErr(baselineX,baselineY2,nBaseline,params2,nfit,basisFn);
	      printf("Baseline parameters for polarisation 1 and 2 are \n");
	      for (k=0;k<nfit;k++)
		printf(" [%d] %g %g\n",k, params1[k],params2[k]);

	    // startCoeff==0 removes the whole fit, including the constant/linear
	    // (continuum) terms -- the original behaviour. -preserveContinuum
	    // starts from degree 2 instead, leaving the linear component (offset
	    // + slope, i.e. the source's continuum flux) in the data and only
	    // subtracting higher-order bandpass ripple, matching livedata
	    // pksbandpass's "continuum" option.
	    if (preserveContinuum && nfit < 3)
	      printf("WARNING: -preserveContinuum has nothing to remove with -nfit %d (need >=3); baseline left unchanged for this dump\n", nfit);
	    startCoeff = preserveContinuum ? 2 : 0;

	    // Remove the baseline
	    for (k=0;k<nchan;k++)
	      {
		freq = inFile->beam[ibeam].bandData[j].astro_data.freq[k];
		xval = normalizeDomain ? (freq-fc)/halfBW : (freq-fc);
		basisFn(xval,v,nfit);
		for (kk=startCoeff;kk<nfit;kk++)
		  {
		    inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k]-=v[kk]*params1[kk];
		    inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k]-=v[kk]*params2[kk];
		  }
		//		printf("output: %.6f %g %g\n",freq,inFile->beam[ibeam].bandData[j].astro_data.pol1[l*nchan+k],inFile->beam[ibeam].bandData[j].astro_data.pol2[l*nchan+k]);
	      }

	    if (fitResidualArpls)
	      residualArplsPass(inFile->beam[ibeam].bandData[j].astro_data.pol1,
				 inFile->beam[ibeam].bandData[j].astro_data.pol2,
				 inFile->beam[ibeam].bandData[j].astro_data.freq,
				 l,nchan,excludeFreq0,excludeFreq1,nExclude,
				 arplsLambda,arplsRatio,arplsMaxit);

	    free(baselineX);
	    free(baselineY1);
	    free(baselineY2);
	    }

	  free(fitY1); free(fitY2);
	  if (strcasecmp(method,"arpls")==0)
	    {
	      free(arplsY1); free(arplsY2); free(arplsZ1); free(arplsZ2);
	      free(arplsX); free(arplsExcluded);
	    }
	  if (strcasecmp(method,"multisine")==0)
	    {
	      free(msY1); free(msY2); free(msX); free(msExcluded);
	    }

	  printf("Replacing %s\n",inFile->beamHeader[ibeam].label);

	  // Get a single array
	  nchan = inFile->beam[ibeam].bandHeader[j].nchan;
	  /* Real npol, NOT a hardcoded 4 (found 2026-08-09: the old
	   * `npol = 4; // FIX ME` unconditionally read pol3/pol4 even for
	   * real npol==3 data - pol4 doesn't exist at all for that data
	   * (unallocated/garbage memory), and writing the output as if it
	   * had 4 real pols when only 3 exist mismatches whatever npol
	   * downstream readers actually use for this band, producing a
	   * periodic dump-stride misalignment - confirmed on real P902
	   * SH2-292E CH data as an exact "every 4th dump" all-zero/NaN
	   * corruption pattern in the final gridded cube, traced all the
	   * way back to this exact line via a debug-instrumented rebuild
	   * (the in-memory arpls-subtracted value was already verified
	   * correct right up to this write). Same bug class fixed earlier
	   * this session in sdhdf_extractBand.c (missing npol==3 case),
	   * different manifestation. */
	  npol = inFile->beam[ibeam].bandHeader[j].npol;
	  ndump = inFile->beam[ibeam].bandHeader[j].ndump;

	  outArr = (float *)malloc(sizeof(float)*nchan*npol*ndump);
	  for (k=0;k<ndump;k++)
	    {
	      for (kk=0;kk<nchan;kk++)
		{
		  outArr[k*npol*nchan + 0*nchan + kk] = inFile->beam[ibeam].bandData[j].astro_data.pol1[k*nchan+kk];
		  if (npol >= 2) outArr[k*npol*nchan + 1*nchan + kk] = inFile->beam[ibeam].bandData[j].astro_data.pol2[k*nchan+kk];
		  if (npol >= 3) outArr[k*npol*nchan + 2*nchan + kk] = inFile->beam[ibeam].bandData[j].astro_data.pol3[k*nchan+kk];
		  if (npol >= 4) outArr[k*npol*nchan + 3*nchan + kk] = inFile->beam[ibeam].bandData[j].astro_data.pol4[k*nchan+kk];
		}
	    }
	  sdhdf_replaceSpectrumData(outFile,inFile->beam[ibeam].bandHeader[j].label,inFile->beamHeader[ibeam].label,j,outArr,ndump,npol,nchan);
	  free(outArr);
      }




      sdhdf_closeFile(inFile);
      sdhdf_closeFile(outFile);
    }

}




void loadBaselineRegions(char *fname, float *baselineX1,float *baselineX2,int *nBaseline)
{
  FILE *fin;

  if (!(fin = fopen(fname,"r")))
    {
      printf("Unable to open >%s<\n",fname);
      exit(1);
    }
  *nBaseline = 0;
  while (!feof(fin))
    {
      if (fscanf(fin,"%f %f",&baselineX1[*nBaseline],&baselineX2[*nBaseline])==2)
	(*nBaseline)++;
    }
  fclose(fin);
}
