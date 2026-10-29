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
// Spectral line fitting. Batch, non-interactive.
//
// Fits one or more Gaussian components, or a hyperfine pattern (e.g. NH3), plus an
// optional polynomial baseline, to the spectra in a frequency or velocity range. Each
// file, band and polarisation is fitted separately; the dumps in a file are averaged
// first (flagged channels excluded). With a rest frequency the fit is done in radio
// velocity, v = c (1 - f/f0), on the frequency axis as stored in the file (so the
// velocities are in whatever frame the file is in, e.g. LSR after sdhdf_modify -lsr_regrid).
//
// Gaussian model:  sum_j A_j exp(-4 ln2 (x-x_j)^2/W_j^2)      W = FWHM
// Hyperfine model: A (1 - exp(-tau(v))), tau(v) = tau_tot sum_i w_i exp(-4 ln2 (v-v0-dv_i)^2/W^2)
// with offsets dv_i and relative strengths w_i (sum 1) from a runtime file. A is
// (J(Tex)-J(Tbg)) times the filling factor on the scale of the data.
//
// Joint hyperfine model (-hfs2, e.g. NH3(1,1) + (2,2)): both patterns share A, v0 and W
// (same Tex and filling factor), each with its own tau_tot. The rotational temperature
// follows from tau_tot(2,2)/tau_tot(1,1) = (20/9) exp(-41.5/Trot) (statistical weights; the
// form behind Ho & Townes 1983's 0.282 main-group constant), and Tkin from Tafalla et al.
// (2004): Tkin = Trot/(1 - Trot/42 ln(1 + 1.1 exp(-16/Trot))), valid for Tkin < ~20 K.
//
// Errors are from the covariance matrix scaled by the residual rms; they assume
// independent channels (not true after linear-interpolation regridding).
//
// Usage:
// sdhdf_lineFit [options] <files>
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdarg.h>
#include "inspecta.h"
#include "hdf5.h"
#include "TKnonlinearFit.h"

#define VNUM "v1.0"
#define MAX_GAUSS 8
#define MAX_POLY 5
#define MAX_PAR (3*MAX_GAUSS+MAX_POLY+1)
#define MAX_HFS 64
#define C_KMS 299792.458

// Model definition (lmcurve_fit's model function takes no user data)
int nGauss = 1;
int nPoly  = 1;            // number of baseline coefficients (order+1): a constant by default
int hfs    = 0;            // 1 = hyperfine model
int nHfs   = 0;
double hfsOff[MAX_HFS],hfsWt[MAX_HFS];
int hfs2   = 0;            // 1 = second hyperfine pattern fitted jointly
int nHfs2  = 0;
double hfs2Off[MAX_HFS],hfs2Wt[MAX_HFS];
double hfs2Ratio = 1;      // rest frequency of the second pattern / the first
double xMid = 0,xHalf = 1; // baseline polynomial in (x-xMid)/xHalf

void help()
{
  printf("sdhdf_lineFit %s: fit Gaussian or hyperfine line profiles\n\n",VNUM);
  printf("sdhdf_lineFit [options] <files>\n\n");
  printf("-fr <f0> <f1>         frequency range to fit (MHz)\n");
  printf("-vr <v0> <v1>         velocity range to fit (km/s; needs a rest frequency)\n");
  printf("-rest <f>             rest frequency (MHz): fit and report in radio velocity\n");
  printf("-ngauss <n>           number of Gaussian components (default 1, max %d)\n",MAX_GAUSS);
  printf("-g <A> <x> <W>        starting guess for a component: peak, centre and FWHM (km/s with\n");
  printf("                      -rest, otherwise MHz). Repeat for each component; otherwise\n");
  printf("                      components are added one at a time at the largest residual\n");
  printf("-hfs <name|file>      hyperfine model: $SDHDF_RUNTIME/spectralLines/hyperfine/<name>.dat\n");
  printf("                      (NH3_11, NH3_22, NH3_33) or a file; gives the rest frequency\n");
  printf("-hfs2 <name|file>     second hyperfine pattern fitted jointly with -hfs (same band): shared\n");
  printf("                      A, v and FWHM, separate tau; reports Trot and Tkin for NH3_11 + NH3_22.\n");
  printf("                      -vr then selects that velocity range around each line\n");
  printf("-w0 <W>               starting FWHM (km/s with -rest, otherwise MHz) (default: from the data)\n");
  printf("-poly <n>             polynomial baseline of order n fitted at the same time (default 0,\n");
  printf("                      a constant; -1 for none)\n");
  printf("-pol <AA|BB|I>        polarisation (default I = (AA+BB)/2 if there are two)\n");
  printf("-o <file>             also write the results to this file\n");
  printf("-model <file>         write data, model and residual (ASCII) for plotting\n");
  printf("-h                    this help\n\n");
  printf("Example (NH3(1,1) with satellites, after sdhdf_sum and sdhdf_fitBaseline):\n");
  printf("  sdhdf_lineFit -hfs NH3_11 -vr -25 35 sum.bl.hdf\n");
  printf("  sdhdf_lineFit -hfs NH3_11 -hfs2 NH3_22 -vr -30 40 sum.bl.hdf\n");
}

double gaussLine(double x,const double *par,int obsNum)
{
  int j;
  double y=0,u;
  for (j=0;j<nGauss;j++)
    {
      u = (x-par[3*j+1])/par[3*j+2];
      y += par[3*j]*exp(-4.0*M_LN2*u*u);
    }
  return y;
}

// par: A, v0, W, ln(tau_tot) [, ln(tau_tot) of the second pattern]
// v is the radio velocity for the first rest frequency
double hfsLine(double v,const double *par,int obsNum)
{
  int i;
  double tau=0,tau2=0,u,v2;
  for (i=0;i<nHfs;i++)
    {
      u = (v-par[1]-hfsOff[i])/par[2];
      tau += hfsWt[i]*exp(-4.0*M_LN2*u*u);
    }
  if (!hfs2) return par[0]*(1.0-exp(-exp(par[3])*tau));
  // the same channel as a radio velocity for the second rest frequency
  v2 = C_KMS*(1-(1-v/C_KMS)/hfs2Ratio);
  for (i=0;i<nHfs2;i++)
    {
      u = (v2-par[1]-hfs2Off[i])/par[2];
      tau2 += hfs2Wt[i]*exp(-4.0*M_LN2*u*u);
    }
  return par[0]*(2.0-exp(-exp(par[3])*tau)-exp(-exp(par[4])*tau2));
}

int nLinePar() {return hfs ? (hfs2 ? 5 : 4) : 3*nGauss;}

double model(double x,const double *par,int obsNum)
{
  int j,np = nLinePar();
  double y = hfs ? hfsLine(x,par,obsNum) : gaussLine(x,par,obsNum),t=(x-xMid)/xHalf,tk=1;
  for (j=0;j<nPoly;j++) {y += par[np+j]*tk; tk *= t;}
  return y;
}

// Invert an n x n matrix in place (Gauss-Jordan). Returns 0 if singular
int invertMatrix(double a[MAX_PAR][MAX_PAR],int n)
{
  int i,j,k;
  double inv[MAX_PAR][MAX_PAR];
  for (i=0;i<n;i++) for (j=0;j<n;j++) inv[i][j] = (i==j);
  for (i=0;i<n;i++)
    {
      int best=i;
      double d;
      for (k=i+1;k<n;k++) if (fabs(a[k][i]) > fabs(a[best][i])) best=k;
      if (fabs(a[best][i]) < 1e-300) return 0;
      for (j=0;j<n;j++) {double t=a[i][j]; a[i][j]=a[best][j]; a[best][j]=t; t=inv[i][j]; inv[i][j]=inv[best][j]; inv[best][j]=t;}
      d = a[i][i];
      for (j=0;j<n;j++) {a[i][j] /= d; inv[i][j] /= d;}
      for (k=0;k<n;k++)
	if (k != i)
	  {
	    double f = a[k][i];
	    for (j=0;j<n;j++) {a[k][j] -= f*a[i][j]; inv[k][j] -= f*inv[i][j];}
	  }
    }
  for (i=0;i<n;i++) for (j=0;j<n;j++) a[i][j] = inv[i][j];
  return 1;
}

// Least-squares fit of model() to (x,y). cov is the covariance matrix scaled by the
// residual rms. Returns the lmmin status
int doFit(double *x,double *y,int n,double *par,int npar,double cov[MAX_PAR][MAX_PAR],double *rms)
{
  int i,j,k;
  double r2=0;
  lm_status_struct status;
  lm_control_struct control = lm_control_double;
  control.maxcall = 5000;

  lmcurve_fit(npar,par,n,x,y,model,&control,&status);
  for (i=0;i<n;i++) r2 += pow(y[i]-model(x[i],par,i),2);
  *rms = sqrt(r2/(n-npar));
  for (j=0;j<npar;j++) for (k=0;k<npar;k++) cov[j][k]=0;
  for (i=0;i<n;i++)
    {
      double g[MAX_PAR],m0 = model(x[i],par,i);
      for (j=0;j<npar;j++)
	{
	  double pp[MAX_PAR],h = 1e-6*(fabs(par[j]) > 1e-12 ? fabs(par[j]) : 1.0);
	  memcpy(pp,par,sizeof(double)*npar); pp[j] += h;
	  g[j] = (model(x[i],pp,i)-m0)/h;
	}
      for (j=0;j<npar;j++) for (k=0;k<npar;k++) cov[j][k] += g[j]*g[k];
    }
  if (invertMatrix(cov,npar))
    {for (j=0;j<npar;j++) for (k=0;k<npar;k++) cov[j][k] *= (*rms)*(*rms);}
  else
    {for (j=0;j<npar;j++) for (k=0;k<npar;k++) cov[j][k] = NAN;}
  return status.info;
}

// Full width at half maximum of the peak at index imax (linear interpolation; x ascending)
double halfWidth(double *x,double *y,int n,int imax,double base)
{
  int i;
  double half = base + 0.5*(y[imax]-base),xl=x[0],xr=x[n-1];
  for (i=imax;i>0;i--) if (y[i-1] < half) {xl = x[i-1]+(half-y[i-1])*(x[i]-x[i-1])/(y[i]-y[i-1]); break;}
  for (i=imax;i<n-1;i++) if (y[i+1] < half) {xr = x[i]+(y[i]-half)*(x[i+1]-x[i])/(y[i]-y[i+1]); break;}
  return xr-xl;
}

int loadHfs(char *name,double *rest,double *hfsOff,double *hfsWt)
{
  char fname[MAX_STRLEN],line[1024];
  FILE *fin;
  double a,b,sum=0;
  int i,nHfs;

  if (strchr(name,'/') || strstr(name,".dat"))
    strcpy(fname,name);
  else
    {
      if (getenv("SDHDF_RUNTIME")==0) {printf("ERROR: SDHDF_RUNTIME is not set\n"); exit(1);}
      sprintf(fname,"%s/spectralLines/hyperfine/%s.dat",getenv("SDHDF_RUNTIME"),name);
    }
  if (!(fin = fopen(fname,"r"))) {printf("ERROR: unable to open hyperfine file %s\n",fname); exit(1);}
  nHfs = 0; *rest = 0;
  while (fgets(line,1024,fin))
    {
      if (line[0]=='#') continue;
      if (*rest == 0) {if (sscanf(line,"%lf",rest)==1) continue;}
      if (sscanf(line,"%lf %lf",&a,&b)==2)
	{
	  if (nHfs == MAX_HFS) {printf("ERROR: more than %d hyperfine components in %s\n",MAX_HFS,fname); exit(1);}
	  hfsOff[nHfs] = a; hfsWt[nHfs] = b; sum += b; nHfs++;
	}
    }
  fclose(fin);
  if (nHfs==0 || *rest <= 0) {printf("ERROR: no rest frequency or components in %s\n",fname); exit(1);}
  for (i=0;i<nHfs;i++) hfsWt[i] /= sum;
  return nHfs;
}

void out2(FILE *f1,FILE *f2,const char *fmt,...)
{
  va_list ap;
  va_start(ap,fmt); vfprintf(f1,fmt,ap); va_end(ap);
  if (f2) {va_start(ap,fmt); vfprintf(f2,fmt,ap); va_end(ap);}
}

int main(int argc,char *argv[])
{
  int i,j,k,b,ib,p,d;
  int nFiles=0,nGuess=0,polSel=-1,nInRange;  // polSel: -1 = I, 0 = AA, 1 = BB
  char fname[MAX_FILES][MAX_STRLEN];
  char outName[MAX_STRLEN]="",modelName[MAX_STRLEN]="",hfsName[MAX_STRLEN]="",hfs2Name[MAX_STRLEN]="";
  double fr0=0,fr1=0,vr0=0,vr1=0,rest=0,w0=0,guess[MAX_GAUSS][3];
  double fr2a=0,fr2b=0;  // -hfs2 with -vr: the velocity range around the second line
  int haveFr=0,haveVr=0;
  FILE *fout=NULL,*fmodel=NULL;
  sdhdf_fileStruct *inFile;
  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES],freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes,nFreqAttributes;

  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-h")==0) {help(); exit(1);}
      else if (strcmp(argv[i],"-fr")==0 && i+2<argc) {sscanf(argv[++i],"%lf",&fr0); sscanf(argv[++i],"%lf",&fr1); haveFr=1;}
      else if (strcmp(argv[i],"-vr")==0 && i+2<argc) {sscanf(argv[++i],"%lf",&vr0); sscanf(argv[++i],"%lf",&vr1); haveVr=1;}
      else if (strcmp(argv[i],"-rest")==0 && i+1<argc) sscanf(argv[++i],"%lf",&rest);
      else if (strcmp(argv[i],"-ngauss")==0 && i+1<argc) sscanf(argv[++i],"%d",&nGauss);
      else if (strcmp(argv[i],"-g")==0 && i+3<argc)
	{
	  if (nGuess == MAX_GAUSS) {printf("ERROR: more than %d components\n",MAX_GAUSS); exit(1);}
	  for (k=0;k<3;k++) sscanf(argv[++i],"%lf",&guess[nGuess][k]);
	  nGuess++;
	}
      else if (strcmp(argv[i],"-hfs")==0 && i+1<argc) {strcpy(hfsName,argv[++i]); hfs=1;}
      else if (strcmp(argv[i],"-hfs2")==0 && i+1<argc) {strcpy(hfs2Name,argv[++i]); hfs2=1;}
      else if (strcmp(argv[i],"-w0")==0 && i+1<argc) sscanf(argv[++i],"%lf",&w0);
      else if (strcmp(argv[i],"-poly")==0 && i+1<argc) {sscanf(argv[++i],"%d",&nPoly); nPoly++;}
      else if (strcmp(argv[i],"-pol")==0 && i+1<argc)
	{
	  i++;
	  if (strcasecmp(argv[i],"AA")==0) polSel=0;
	  else if (strcasecmp(argv[i],"BB")==0) polSel=1;
	  else if (strcasecmp(argv[i],"I")==0) polSel=-1;
	  else {printf("ERROR: -pol must be AA, BB or I\n"); exit(1);}
	}
      else if (strcmp(argv[i],"-o")==0 && i+1<argc) strcpy(outName,argv[++i]);
      else if (strcmp(argv[i],"-model")==0 && i+1<argc) strcpy(modelName,argv[++i]);
      else if (argv[i][0]=='-') {printf("ERROR: unknown option %s (sdhdf_lineFit -h for help)\n",argv[i]); exit(1);}
      else
	{
	  if (nFiles == MAX_FILES) {printf("ERROR: more than %d files\n",MAX_FILES); exit(1);}
	  strcpy(fname[nFiles++],argv[i]);
	}
    }
  if (nGuess > 0) nGauss = nGuess;
  if (hfs)
    {
      double hrest;
      nHfs = loadHfs(hfsName,&hrest,hfsOff,hfsWt);
      if (rest == 0) rest = hrest;
    }
  if (hfs2)
    {
      double hrest2;
      if (!hfs) {printf("ERROR: -hfs2 needs -hfs\n"); exit(1);}
      nHfs2 = loadHfs(hfs2Name,&hrest2,hfs2Off,hfs2Wt);
      hfs2Ratio = hrest2/rest;
      if (haveVr) {fr2a = hrest2*(1-fmax(vr0,vr1)/C_KMS); fr2b = hrest2*(1-fmin(vr0,vr1)/C_KMS);}
    }
  if (nFiles==0) {help(); exit(1);}
  if (nGauss < 1 || nGauss > MAX_GAUSS) {printf("ERROR: -ngauss must be 1 to %d\n",MAX_GAUSS); exit(1);}
  if (nPoly < 0 || nPoly > MAX_POLY+1) {printf("ERROR: -poly must be -1 to %d\n",MAX_POLY); exit(1);}
  if (haveVr && rest==0) {printf("ERROR: -vr needs a rest frequency (-rest or -hfs)\n"); exit(1);}
  if (haveVr)
    {
      // Radio convention: f = f0 (1 - v/c)
      fr0 = rest*(1-fmax(vr0,vr1)/C_KMS); fr1 = rest*(1-fmin(vr0,vr1)/C_KMS); haveFr=1;
    }
  if (haveFr && fr1 < fr0) {double t=fr0; fr0=fr1; fr1=t;}
  if (strlen(outName) > 0 && !(fout = fopen(outName,"w"))) {printf("ERROR: unable to open %s\n",outName); exit(1);}
  if (strlen(modelName) > 0 && !(fmodel = fopen(modelName,"w"))) {printf("ERROR: unable to open %s\n",modelName); exit(1);}

  out2(stdout,fout,"# sdhdf_lineFit %s: %s%s%s%s, %s baseline\n",VNUM,hfs ? "hyperfine " : "Gaussian",
       hfs ? hfsName : "",hfs2 ? " + " : "",hfs2Name,nPoly==0 ? "no" : (nPoly==1 ? "constant" : "polynomial"));
  if (rest > 0) out2(stdout,fout,"# rest frequency %.6f MHz; radio velocities in the frame of the file's frequency axis\n",rest);
  if (hfs2)
    out2(stdout,fout,"# file band pol A err v(km/s) err FWHM(km/s) err tau_tot err tau2_tot err Tex err Trot err Tkin rms npts unit\n");
  else if (hfs)
    out2(stdout,fout,"# file band pol A err v(km/s) err FWHM(km/s) err tau_tot err tau_main A*tau err Tex err Tpeak integ(km/s) rms npts unit\n");
  if (hfs2)
    out2(stdout,fout,"# Tex from A = J(Tex)-J(2.73 K), valid for a filled beam on the T_MB scale; Trot from tau2_tot/tau_tot; Tkin (Tafalla et al. 2004)\n");
  else if (hfs)
    out2(stdout,fout,"# tau_main: components within 2 km/s of v; Tex from A = J(Tex)-J(2.73 K), valid for a filled beam on the T_MB scale\n");
  else if (rest > 0)
    out2(stdout,fout,"# file band pol comp peak err v(km/s) err FWHM(km/s) err integ(km/s) err f(MHz) rms npts unit\n");
  else
    out2(stdout,fout,"# file band pol comp peak err f(MHz) err FWHM(kHz) err integ(kHz) err rms npts unit\n");

  inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct));
  for (j=0;j<nFiles;j++)
    {
      sdhdf_initialiseFile(inFile);
      if (sdhdf_openFile(fname[j],inFile,1)==-1)
	{printf("WARNING: unable to open %s - skipped\n",fname[j]); continue;}
      sdhdf_loadMetaData(inFile);
      nInRange = 0;
      for (b=0;b<inFile->nBeam;b++)
	for (ib=0;ib<inFile->beam[b].nBand;ib++)
	  {
	    sdhdf_bandHeaderStruct *bh = &(inFile->beam[b].bandHeader[ib]);
	    int nchan = bh->nchan,ndump = bh->ndump,npol = bh->npol,np0,np1,n;
	    double lo = fmin(bh->f0,bh->f1),hi = fmax(bh->f0,bh->f1);
	    double *x,*y,*fq;
	    char unit[MAX_STRLEN]="unknown";

	    if (haveFr && (fr1 < lo || fr0 > hi)) continue;
	    if (fr2b > 0 && (fr2b < lo || fr2a > hi))
	      {printf("WARNING: %s %s does not cover the -hfs2 line - skipped\n",fname[j],bh->label); continue;}
	    if (rest > 0 && !haveFr && (rest < lo || rest > hi)) continue;
	    nInRange++;
	    if (polSel == 1 && npol < 2) {printf("WARNING: %s %s has one polarisation - skipped\n",fname[j],bh->label); continue;}
	    sdhdf_loadBandData(inFile,b,ib,1);
	    sdhdf_loadDataFreqAttributes(inFile,b,ib,dataAttributes,&nDataAttributes,freqAttributes,&nFreqAttributes);
	    sdhdf_getAttributeString(dataAttributes,nDataAttributes,"UNIT",unit);
	    if (strlen(unit)==0 || strcasecmp(unit,"None")==0) strcpy(unit,"unknown");
	    x = (double *)malloc(sizeof(double)*nchan); y = (double *)malloc(sizeof(double)*nchan);
	    fq = (double *)malloc(sizeof(double)*nchan);
	    if (polSel >= 0) {np0 = np1 = polSel;} else {np0 = 0; np1 = (npol > 1) ? 1 : 0;}

	    // One spectrum per band: the selected polarisation, or the mean of AA and BB.
	    // (a one-pass loop, so that "break" skips to the clean-up)
	    for (p=0;p<1;p++)
	      {
		double par[MAX_PAR],cov[MAX_PAR][MAX_PAR],rms=0,ymax=-1e300,xl,fRef=0,xScale = (rest > 0) ? 1 : 1e3;
		int npar,imax=0,info;
		const char *polLabel = (polSel==0) ? "AA" : (polSel==1) ? "BB" : (np1 > np0 ? "I" : "AA");

		// Average the dumps, channel by channel, excluding flagged and non-finite values
		n = 0;
		for (k=0;k<nchan;k++)
		  {
		    double f = inFile->beam[b].bandData[ib].astro_data.freq[k],s=0;
		    int m=0,q;
		    if (haveFr && (f < fr0 || f > fr1) && !(fr2b > 0 && f >= fr2a && f <= fr2b)) continue;
		    for (d=0;d<ndump;d++)
		      {
			if (inFile->beam[b].bandData[ib].astro_data.flag[d*nchan+k]) continue;
			for (q=np0;q<=np1;q++)
			  {
			    float v = (q==0) ? inFile->beam[b].bandData[ib].astro_data.pol1[d*nchan+k] :
			      inFile->beam[b].bandData[ib].astro_data.pol2[d*nchan+k];
			    if (isfinite(v)) {s += v; m++;}
			  }
		      }
		    if (m == 0) continue;
		    fq[n] = f; y[n] = s/m; n++;
		  }
		// x: radio velocity (km/s) or frequency (MHz), in ascending order
		// (without a rest frequency, kHz from the middle of the range: a parameter-relative
		// derivative step on the frequency itself would be wider than the line)
		fRef = (rest > 0 || n == 0) ? 0 : 0.5*(fq[0]+fq[n-1]);
		for (k=0;k<n;k++) x[k] = (rest > 0) ? C_KMS*(1-fq[k]/rest) : 1e3*(fq[k]-fRef);
		if (n > 1 && x[n-1] < x[0])
		  for (k=0;k<n/2;k++)
		    {
		      double t;
		      t=x[k]; x[k]=x[n-1-k]; x[n-1-k]=t;
		      t=y[k]; y[k]=y[n-1-k]; y[n-1-k]=t;
		      t=fq[k]; fq[k]=fq[n-1-k]; fq[n-1-k]=t;
		    }
		npar = nLinePar()+nPoly;
		if (n < npar+5) {printf("WARNING: %s %s: only %d channels in range - skipped\n",fname[j],bh->label,n); break;}
		xMid = 0.5*(x[0]+x[n-1]); xHalf = 0.5*(x[n-1]-x[0]);

		// Starting point: zero baseline; the strongest channel for the first line
		for (k=0;k<npar;k++) par[k] = 0;
		for (k=0;k<n;k++) if (y[k] > ymax) {ymax = y[k]; imax = k;}
		xl = (w0 > 0) ? w0*xScale : fmax(halfWidth(x,y,n,imax,0),2*fabs(x[1]-x[0]));
		if (hfs)
		  {
		    double m1;
		    par[0] = 1; par[2] = xl; par[3] = log(1.0);
		    if (hfs2) par[4] = log(0.3);
		    // the strongest channel is in the main group: put v0 at its strongest component
		    for (i=0,k=0;i<nHfs;i++) if (hfsWt[i] > hfsWt[k]) k=i;
		    par[1] = x[imax]-hfsOff[k];
		    m1 = hfsLine(x[imax],par,0);
		    par[0] = (m1 > 0) ? ymax/m1 : ymax;
		    info = doFit(x,y,n,par,npar,cov,&rms);
		  }
		else if (nGuess > 0)
		  {
		    for (i=0;i<nGauss;i++)
		      {par[3*i] = guess[i][0]; par[3*i+1] = (guess[i][1]-fRef)*xScale; par[3*i+2] = guess[i][2]*xScale;}
		    info = doFit(x,y,n,par,npar,cov,&rms);
		  }
		else
		  {
		    // Add components one at a time, each at the largest residual, refitting all
		    int nTot = nGauss,np;
		    for (nGauss=1;nGauss<=nTot;nGauss++)
		      {
			int ir=0;
			double rmax=-1e300,*r = (double *)malloc(sizeof(double)*n);
			np = 3*nGauss;
			// residual from the fit with one component fewer
			nGauss--;
			for (k=0;k<n;k++) {r[k] = y[k]-((nGauss > 0) ? model(x[k],par,k) : 0); if (r[k] > rmax) {rmax = r[k]; ir = k;}}
			nGauss++;
			// the baseline coefficients follow the last component: move them up
			for (k=nPoly-1;k>=0;k--) par[np+k] = (nGauss > 1) ? par[np-3+k] : 0;
			par[np-3] = rmax; par[np-2] = x[ir];
			par[np-1] = (nGauss==1) ? xl : fmax(halfWidth(x,r,n,ir,0),2*fabs(x[1]-x[0]));
			npar = np+nPoly;
			info = doFit(x,y,n,par,npar,cov,&rms);
			free(r);
		      }
		    nGauss = nTot;
		  }
		if (info < 0) printf("WARNING: %s %s: fit did not converge\n",fname[j],bh->label);

		if (hfs2)
		  {
		    double tau = exp(par[3]),tau2 = exp(par[4]),T0 = 4.799243e-5*rest,jbg = T0/(exp(T0/2.7315)-1);
		    double tex = NAN,etex = NAN,trot = NAN,etrot = NAN,tkin = NAN,q;
		    par[2] = fabs(par[2]);
		    if (par[0]+jbg > 0)
		      {
		        double u = T0/(par[0]+jbg);
		        tex = T0/log(1+u);
		        etex = tex*tex/T0*u*u/(1+u)/T0*sqrt(cov[0][0]);
		      }
		    q = 0.45*tau2/tau; // = exp(-41.5/Trot)
		    if (q > 0 && q < 1)
		      {
		        trot = -41.5/log(q);
		        etrot = trot*trot/41.5*sqrt(cov[3][3]+cov[4][4]-2*cov[3][4]);
		        tkin = trot/(1-trot/42.0*log(1+1.1*exp(-16.0/trot)));
		      }
		    out2(stdout,fout,"%s %s %s %.5g %.2g %.4f %.2g %.4f %.2g %.4g %.2g %.4g %.2g %.4g %.2g %.4g %.2g %.4g %.3g %d %s\n",
		         fname[j],bh->label,polLabel,par[0],sqrt(cov[0][0]),par[1],sqrt(cov[1][1]),par[2],sqrt(cov[2][2]),
		         tau,tau*sqrt(cov[3][3]),tau2,tau2*sqrt(cov[4][4]),tex,etex,trot,etrot,tkin,rms,n,unit);
		  }
		else if (hfs)
		  {
		    double tau = exp(par[3]),etau = tau*sqrt(cov[3][3]),tmain=0,at,eat,tpk=-1e300,integ=0;
		    par[2] = fabs(par[2]);
		    for (i=0;i<nHfs;i++) if (fabs(hfsOff[i]) < 2.0) tmain += hfsWt[i];
		    // A*tau and its error, d(A tau) = tau dA + A tau d(ln tau)
		    at = par[0]*tau;
		    eat = tau*sqrt(cov[0][0] + par[0]*par[0]*cov[3][3] + 2*par[0]*cov[0][3]);
		    for (k=0;k<4000;k++)
		      {
			double v = x[0]+(x[n-1]-x[0])*k/3999.0,m1 = hfsLine(v,par,0);
			if (m1 > tpk) tpk = m1;
			integ += m1*(x[n-1]-x[0])/3999.0;
		      }
		    // Excitation temperature from A = J(Tex) - J(Tbg), J(T) = T0/(exp(T0/T)-1), T0 = h nu/k
		    {
		      double T0 = 4.799243e-5*rest,jbg = T0/(exp(T0/2.7315)-1),tex = NAN,etex = NAN;
		      if (par[0]+jbg > 0)
			{
			  double u = T0/(par[0]+jbg);
			  tex = T0/log(1+u);
			  etex = tex*tex/T0*u*u/(1+u)/T0*sqrt(cov[0][0]); // dTex/dA
			}
		      out2(stdout,fout,"%s %s %s %.5g %.2g %.4f %.2g %.4f %.2g %.4g %.2g %.4g %.5g %.2g %.4g %.2g %.5g %.5g %.3g %d %s\n",
			   fname[j],bh->label,polLabel,par[0],sqrt(cov[0][0]),par[1],sqrt(cov[1][1]),par[2],sqrt(cov[2][2]),
			   tau,etau,tau*tmain,at,eat,tex,etex,tpk,integ,rms,n,unit);
		    }
		  }
		else
		  for (i=0;i<nGauss;i++)
		    {
		      double A = par[3*i],x0 = par[3*i+1],W = fabs(par[3*i+2]);
		      double eA = sqrt(cov[3*i][3*i]),ex = sqrt(cov[3*i+1][3*i+1]),eW = sqrt(cov[3*i+2][3*i+2]);
		      double k0 = 0.5*sqrt(M_PI/M_LN2); // integral = k0 A W
		      double integ = k0*A*W,einteg = k0*sqrt(W*W*cov[3*i][3*i] + A*A*cov[3*i+2][3*i+2] + 2*A*W*cov[3*i][3*i+2]);
		      if (rest > 0)
			out2(stdout,fout,"%s %s %s %d %.5g %.2g %.4f %.2g %.4f %.2g %.5g %.2g %.6f %.3g %d %s\n",
			     fname[j],bh->label,polLabel,i+1,A,eA,x0,ex,W,eW,integ,einteg,rest*(1-x0/C_KMS),rms,n,unit);
		      else
			out2(stdout,fout,"%s %s %s %d %.5g %.2g %.6f %.2g %.4f %.2g %.5g %.2g %.3g %d %s\n",
			     fname[j],bh->label,polLabel,i+1,A,eA,fRef+x0/1e3,ex/1e3,W,eW,integ,einteg,rms,n,unit);
		    }
		if (fmodel)
		  {
		    fprintf(fmodel,"# %s %s %s: freq(MHz) %s data model residual\n",fname[j],bh->label,polLabel,(rest > 0) ? "v(km/s)" : "x(kHz from the middle)");
		    for (k=0;k<n;k++)
		      {
			double m1 = model(x[k],par,k);
			fprintf(fmodel,"%.6f %.5f %.6g %.6g %.6g\n",fq[k],x[k],y[k],m1,y[k]-m1);
		      }
		    fprintf(fmodel,"\n\n");
		  }
	      }
	    free(x); free(y); free(fq);
	    sdhdf_releaseBandData(inFile,b,ib,1);
	  }
      if (nInRange == 0) printf("WARNING: no band in %s covers the requested range\n",fname[j]);
      sdhdf_closeFile(inFile);
    }
  free(inFile);
  if (fout) fclose(fout);
  if (fmodel) fclose(fmodel);
  return 0;
}
