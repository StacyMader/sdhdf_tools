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


// To fix:
//
// Should check if the user actually wants polarisation and flux calibration, or just 1
// Need a way to read the calibration information from an earlier file - or inject an earlier cal into a different file
// Need a way to specify which fluxcal/pcm file to use (and how the user can know what options exist)
// Currrently hardcode alpha = -45 degrees in sdhdfProc_calibration.c -- FIX THIS!
// Currently always time-averaging the noise source signal
// FIX ME: IMPORTANT: ISSUE IN THAT SHOULDN'T INTERPOLATE USING BAD ENTIRES (AS THEY ARE ZERO) (important for noise source stokes)
// Must work with older-style, non-normalised files.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "inspecta.h"
#include "TKfit.h"
#include "sdhdf_opacity.h"

#define VNUM "v2.0"
#define VERSION "v0.5"
#define MAX_POL_CAL_CHAN 4096    // FIX ME -- SHOULD SET DYNAMICALLY
#define MAX_RFI 512              // as in sdhdf_autoFlag.c
#define CAL_MEDIAN_WIDTH 15      // running median for the noise source outlier test (cal channels)
#define CAL_OUTLIER_FRAC 0.1     // ... and an outlier must also differ by 10% of the (AA+BB)/2 level

int calFlag = 1;                 // flag bad noise source channels (-noCalFlag turns this off)
double crossCohMin = 0.5;        // noise source cross-term coherence below which the cross terms are not used
int forceCross = 0;              // -forceCross: use the cross terms whatever their coherence
// -pcm <file|auto|nearest>: PSRCHIVE polarimetric calibration model (noise-source Stokes + feed terms)
char pcmFileArg[1024] = "";
int pcmFeed = 0;
int normMeasured = 0;            // -normMeasured: hit-normalisation factor measured from the two streams                 // -pcmFeed: also invert the PCM's feed terms (b_1,b_2,r_1,r_2) on the sky

void processFile(char *fname,char *oname, int stabiliseType,int out_npol,char *fluxCalFile, int fluxCalMethod,int polCalMethod,int tcal,int verbose,char *args,double tdumpAstro,int setTdumpAstro,double tdumpCal,int nchanAstro,int setNchanAstro,int normCal,int normAstro,int applyOpacity);

void help()
{
  printf("\nsdhdf_calibrate:  %s\n",VNUM);
  printf("INSPECTA version: %s\n",SOFTWARE_VER);
  printf("Authors:          G. Hobbs\n");
  printf("Software to calibrate SDHDF files\n");

  printf("\nCommand line arguments:\n\n");
  printf("-h                This help\n");
  printf("-e <ext>          Output file extension\n");
  printf("-fluxcal <file>   Flux calibration file (in $SDHDF_RUNTIME/observatory/<obs>/calibration/<rcvr>/),\n");
  printf("                  giving spectra in Jy. 'auto' (the default): the automatic_selection_fluxcal.txt\n");
  printf("                  entry for the observation date if that file is present, otherwise the file\n");
  printf("                  nearest in time. 'nearest': always the file nearest in time. The file used and\n");
  printf("                  its distance in days are printed (warning if > 30 days). sdhdf_fetchFluxcal\n");
  printf("                  downloads the published Parkes files\n");
  printf("-tcal             Calibrate with the noise source temperature instead, giving spectra in K\n");
  printf("-noCalFlag        Use every noise source channel. By default, channels with a non-positive\n");
  printf("                  AA or BB step, in the persistent RFI list, or 3-sigma (MAD) outliers from a\n");
  printf("                  running median of AA, BB, Re or Im (and by > 10%% of the level) are replaced by\n");
  printf("                  interpolation between the nearest good channels. With fewer than a quarter of\n");
  printf("                  the channels good, the band is flagged\n");
  printf("-crossMin <x>     Minimum coherence |AB_cal|/sqrt(AA_cal BB_cal) of the noise source (median over the\n");
  printf("                  band, default 0.5; normally ~0.99). Below it the cross terms are unusable (e.g. UWL\n");
  printf("                  sub-bands 16, 18-21 at MJD 59623-59695): AA and BB are calibrated without them\n");
  printf("                  (rotated with no cross power), the cross-pol outputs are set to 0 and a warning is\n");
  printf("                  printed. AA+BB is unchanged. Per-pol AA/BB then assume no linear polarisation\n");
  printf("-forceCross       Use the noise source cross terms whatever their coherence (the old behaviour)\n");
  printf("-pcm <file>       Polarimetric calibration with a PSRCHIVE model (.pcm, from tracks of PSR\n");
  printf("                  J0437-4715; sdhdf_fetchFluxcal downloads the published ones): 'auto' or\n");
  printf("                  'nearest' = the one nearest in time in the runtime directory, or a file. Uses the\n");
  printf("                  noise source's measured Stokes (Q,U,V)/I instead of assuming it is 100%% linearly\n");
  printf("                  polarised at 45 deg: removes the I -> AA-BB leakage and the U -> V phase error (up to\n");
  printf("                  ~14%% and ~20 deg near 4 GHz). Stokes I changes at second order (by -q^2, q the noise\n");
  printf("                  source's fraction along a receptor): -2%% at 3.8 GHz, where it brings 1934-638 to\n");
  printf("                  the flux model (1.018 -> 1.000)\n");
  printf("-pcmFeed          With -pcm: also invert the PCM's feed terms (b_1,b_2,r_1,r_2) on the sky. Changes\n");
  printf("                  Q, U, V by <= 1%%; their sign and placement are not yet verified for the UWL\n");
  printf("-fluxcalMethod <n> Flux cal across frequency: 0 = nearest channel, 1 = spline (default), 2 = band mean\n");
  printf("-polcalMethod <n> Noise source across frequency: 0 = nearest channel, 1 = spline (default),\n");
  printf("                  2 = band mean, 3 = linear fit\n");
  printf("-s <n>            Stabilisation by the noise source: 1 = AA/AA_cal, BB/BB_cal, cross terms /|AB_cal|^2\n");
  printf("                  (default); 2 = cross terms /(|AB_cal| sqrt(AA_cal BB_cal)); 3 = AA, BB gains from AB_cal\n");
  printf("-p <n>            Number of output polarisations: not implemented, all are written (warning)\n");
  printf("-norm             For UWL data from before MJD 59416 (2021-07-21), not normalised by the number\n");
  printf("                  of hits: scale by (nchan_astro/nchan_cal)(1/32)(tdump_cal/tdump_astro).\n");
  printf("                  nchan_astro and tdump_astro are the file's own unless -nchanAstro <n> and\n");
  printf("                  -tdumpAstro <s> give the original values (data averaged before calibrating)\n");
  printf("-v, -V            Verbose; -V also writes sdhdf_calibrate.fluxcalInput and .interpolations\n");
  printf("-normMeasured     As -norm, but the factor is measured from the file: median of mean(cal on, cal off)\n");
  printf("                  / astronomy over the noise-source channels. Needed where the formula does not hold\n");
  printf("                  (2019 UWL data: ~16.7x the formula). Raw or time-averaged scans only, not ON-OFF\n");
  printf("                  differences (their astronomy data no longer match the noise source's levels)\n");
  printf("-opacity          Apply ITU-R P.676 atmospheric opacity correction using\n");
  printf("                  ground weather recorded in the file (skipped with a\n");
  printf("                  warning where weather data is unavailable, e.g. older\n");
  printf("                  SDHDF files)\n");

  printf("\nExample:\n\n");
  printf("sdhdf_calibrate -e cal uwl_*.hdf.T.f1024\n\n");

  exit(1);
}

static int cmpFloat(const void *a,const void *b)
{
  float x = *(const float *)a, y = *(const float *)b;
  return (x > y) - (x < y);
}

// Running median of v over the channels not yet marked bad (NAN where there are none). Off the
// ends the end channel is repeated, so that the steep roll-off at the band edges is followed
static void runningMedian(const float *v,int n,const unsigned char *bad,float *med)
{
  float *w = (float *)malloc(sizeof(float)*CAL_MEDIAN_WIDTH);
  int k,i,m,h = CAL_MEDIAN_WIDTH/2;
  for (k=0;k<n;k++)
    {
      for (m=0,i=k-h;i<=k+h;i++)
	{
	  int ic = (i < 0) ? 0 : ((i >= n) ? n-1 : i);
	  if (!bad[ic]) w[m++] = v[ic];
	}
      if (m==0) {med[k] = NAN; continue;}
      qsort(w,m,sizeof(float),cmpFloat);
      med[k] = (m%2) ? w[m/2] : 0.5*(w[m/2-1]+w[m/2]);
    }
  free(w);
}

// Mark (bad[k] = 1) channels of v that differ from the running median by more than 3 sigma
// (sigma = 1.4826 x the median absolute deviation over the good channels) and by more than
// CAL_OUTLIER_FRAC of level[k]. The second condition stops the curvature of the band edges
// counting as outliers when the noise is very low (the noise source is averaged over the file)
static void flagOutliers(const float *v,int n,const float *level,unsigned char *bad)
{
  float *res = (float *)malloc(sizeof(float)*n),*w = (float *)malloc(sizeof(float)*n),sig;
  int k,nr=0;

  runningMedian(v,n,bad,res);
  for (k=0;k<n;k++) res[k] = (bad[k]) ? NAN : v[k]-res[k];
  for (k=0;k<n;k++) if (isfinite(res[k])) w[nr++] = fabs(res[k]);
  if (nr > 0)
    {
      qsort(w,nr,sizeof(float),cmpFloat);
      sig = 1.4826*w[nr/2];
      for (k=0;k<n;k++)
	if (isfinite(res[k]) && fabs(res[k]) > 3*sig && fabs(res[k]) > CAL_OUTLIER_FRAC*fabs(level[k])) bad[k] = 1;
    }
  free(res); free(w);
}

// Flag bad noise source channels (non-positive AA or BB step, persistent RFI, outliers) and
// replace them by linear interpolation between the nearest good channels (the nearest good
// value beyond the ends). Returns the number of good channels
int cleanNoiseSource(sdhdf_fileStruct *inFile,int b,int j,float *freq,float *aa,float *bb,float *re,float *im,int n)
{
  static sdhdf_rfi *rfi = NULL;
  static int nRFI = -1;
  unsigned char *bad = (unsigned char *)calloc(n,1);
  float *v[4] = {aa,bb,re,im};
  double mjd = inFile->beam[b].bandData[j].astro_obsHeader[0].mjd + inFile->beam[b].bandData[j].astro_obsHeader[0].fractional_mjd;
  int k,i,p,nGood=0,nNeg=0,nRFIch=0;

  if (nRFI < 0)
    {
      rfi = (sdhdf_rfi *)malloc(sizeof(sdhdf_rfi)*MAX_RFI);
      sdhdf_loadPersistentRFI(rfi,&nRFI,MAX_RFI,inFile->primary[0].telescope);
    }
  for (k=0;k<n;k++)
    {
      if (!(aa[k] > 0 && bb[k] > 0) || !isfinite(re[k]) || !isfinite(im[k])) {bad[k] = 1; nNeg++; continue;}
      for (i=0;i<nRFI;i++)
	if (freq[k] > rfi[i].f0 && freq[k] < rfi[i].f1 && mjd >= rfi[i].mjd0 && mjd <= rfi[i].mjd1 &&
	    (strcasecmp(rfi[i].receiver,"all")==0 || strcasecmp(rfi[i].receiver,inFile->primary[0].rcvr)==0))
	  {bad[k] = 1; nRFIch++; break;}
    }
  {
    float *lev = (float *)malloc(sizeof(float)*n),*sum = (float *)malloc(sizeof(float)*n);
    for (k=0;k<n;k++) sum[k] = 0.5*(aa[k]+bb[k]);
    runningMedian(sum,n,bad,lev);
    for (p=0;p<4;p++) flagOutliers(v[p],n,lev,bad);
    free(lev); free(sum);
  }
  for (k=0;k<n;k++) if (!bad[k]) nGood++;
  printf("Noise source %s: %d of %d channels flagged (%d non-positive, %d persistent RFI, %d outliers)\n",
	 inFile->beam[b].bandHeader[j].label,n-nGood,n,nNeg,nRFIch,n-nGood-nNeg-nRFIch);
  if (nGood > 0)
    for (k=0;k<n;k++)
      {
	int k0,k1;
	if (!bad[k]) continue;
	for (k0=k-1;k0>=0 && bad[k0];k0--);
	for (k1=k+1;k1<n && bad[k1];k1++);
	for (p=0;p<4;p++)
	  {
	    if (k0 < 0) v[p][k] = v[p][k1];
	    else if (k1 >= n) v[p][k] = v[p][k0];
	    else v[p][k] = v[p][k0] + (v[p][k1]-v[p][k0])*(freq[k]-freq[k0])/(freq[k1]-freq[k0]);
	  }
      }
  free(bad);
  return nGood;
}

int main(int argc,char *argv[])
{
  int i;
  int nFiles=0;
  char fname[MAX_FILES][MAX_STRLEN];
  char oname[MAX_STRLEN];
  char extension[MAX_STRLEN];
  int verbose=0;
  int stabiliseType=1;
  int out_npol = 4;
  int setNpol = 0;
  char fluxCalFile[1024] = "auto";
  int tcal=0; // Using Scal if 0, or Tcal = 1
  int fluxCalMethod = 1; // 0 = closest, 1 = spline, 2 = average
  int polCalMethod = 1;  // 0 = closest, 1 = spline, 2 = average
  char args[MAX_ARGLEN]="";
  double tdumpAstro=-1;
  int setTdumpAstro=0;
  double tdumpCal=-1;
  int nchanAstro=-1;
  int setNchanAstro=0;
  int normCal=0;
  int normAstro=0;
  int applyOpacity=0;
  strcpy(extension,"calibrate");

  sdhdf_storeArguments(args,MAX_ARGLEN,argc,argv);

  if (argc==1)
	help();
  
  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-h")==0)
	help();
      else if (strcmp(argv[i],"-v")==0)
	verbose=1;
      else if (strcmp(argv[i],"-tdumpAstro")==0)
	{sscanf(argv[++i],"%lf",&tdumpAstro); setTdumpAstro=1;}
      else if (strcmp(argv[i],"-nchanAstro")==0)
	{sscanf(argv[++i],"%d",&nchanAstro); setNchanAstro=1;}
      else if (strcmp(argv[i],"-norm")==0)
	{
	  normCal=1;
	  normAstro=1;
	}
      else if (strcmp(argv[i],"-normMeasured")==0)
	{
	  normCal=1;
	  normAstro=1;
	  normMeasured=1;
	}
      else if (strcmp(argv[i],"-opacity")==0)
	applyOpacity=1;
      else if (strcmp(argv[i],"-V")==0)
	verbose=2;    
      else if (strcmp(argv[i],"-e")==0)
	strcpy(extension,argv[++i]);
      else if (strcmp(argv[i],"-tcal")==0)
	tcal=1;
      else if (strcasecmp(argv[i],"-fluxcalMethod")==0)
	sscanf(argv[++i],"%d",&fluxCalMethod);
      else if (strcasecmp(argv[i],"-noCalFlag")==0)
	calFlag=0;
      else if (strcasecmp(argv[i],"-pcm")==0)
	{
	  if (i+1 >= argc) { printf("ERROR: -pcm needs a file name, 'auto' or 'nearest'\n"); exit(1); }
	  strcpy(pcmFileArg,argv[++i]);
	}
      else if (strcasecmp(argv[i],"-pcmFeed")==0)
	pcmFeed = 1;
      else if (strcasecmp(argv[i],"-crossMin")==0)
	sscanf(argv[++i],"%lf",&crossCohMin);
      else if (strcasecmp(argv[i],"-forceCross")==0)
	forceCross=1;
      else if (strcasecmp(argv[i],"-polcalMethod")==0)
	sscanf(argv[++i],"%d",&polCalMethod);
      else if (strcmp(argv[i],"-fluxcal")==0 || strcmp(argv[i],"-scal")==0)
	strcpy(fluxCalFile,argv[++i]);
      else if (strcmp(argv[i],"-s")==0)
	sscanf(argv[++i],"%d",&stabiliseType);
      else if (strcmp(argv[i],"-p")==0)
	{sscanf(argv[++i],"%d",&out_npol); setNpol=1;}
      else
	{
	  if (nFiles >= MAX_FILES)
	    {printf("ERROR: too many input files (max %d)\n",MAX_FILES); exit(1);}
	  if (strlen(argv[i]) >= MAX_STRLEN)
	    {printf("ERROR: file name too long (max %d characters): %s\n",MAX_STRLEN-1,argv[i]); exit(1);}
	  strcpy(fname[nFiles++],argv[i]);
	}
    }
  if (setNpol)
    printf("WARNING: -p %d ignored: reducing the number of output polarisations is not implemented; all are written\n",out_npol);
  if (pcmFileArg[0] && stabiliseType != 1)
    {
      printf("ERROR: -pcm needs the default stabilisation (-s 1)\n");
      exit(1);
    }
  printf("Processing: %d files\n",nFiles);
  printf("Flux cal file: %s\n",fluxCalFile);
  printf("\n");
  for (i=0;i<nFiles;i++)
    {
      printf("Processing file: %s\n",fname[i]);
      sdhdf_formOutputFilename(fname[i],extension,oname);
      processFile(fname[i],oname,stabiliseType,out_npol,fluxCalFile,fluxCalMethod,polCalMethod,tcal,verbose,args,tdumpAstro,setTdumpAstro,tdumpCal,nchanAstro,setNchanAstro,normCal,normAstro,applyOpacity);
    }

}
// 1 if procArgs contains any of the space-separated options in opts
static int hasOption(char *procArgs,const char *opts[],int nOpts)
{
  char copy[1024],*tok;
  int i;
  strncpy(copy,procArgs,1023); copy[1023]='\0';
  for (tok=strtok(copy," \t\n");tok!=NULL;tok=strtok(NULL," \t\n"))
    for (i=0;i<nOpts;i++)
      if (strcmp(tok,opts[i])==0) return 1;
  return 0;
}

// Whether the astronomy data are time-weighted sums (1) or means (0), from the file's
// history. The noise source spectra are always per-dump means, so the ratio
// astronomy/noise source only gives K or Jy if the astronomy is a mean too:
// sdhdf_modify -T/-Tsum/-tsum forms sum(w*x) with w = dump time x channel width (the
// weights then hold sum(w)), so those data must be divided by the weights first.
// Combinations that are neither (e.g. a plain sdhdf_sum of means) are an error.
int dataAreTimeSums(sdhdf_fileStruct *inFile)
{
  const char *sumOpts[]  = {"-T","-Tsum","-tsum"};
  const char *meanOpts[] = {"-Tav","-tav"};
  const char *sumMeanOpts[] = {"-divN","-weight","-clip"};
  int i,sums=0;

  for (i=0;i<inFile->nHistory;i++)
    {
      char *proc = inFile->history[i].proc_name;
      char *pargs = inFile->history[i].proc_args;
      if (strcmp(proc,"sdhdf_modify")==0)
	{
	  if (hasOption(pargs,sumOpts,3)) sums=1;
	  else if (hasOption(pargs,meanOpts,2)) sums=0;
	}
      else if (strcmp(proc,"sdhdf_sum")==0)
	{
	  int mean = hasOption(pargs,sumMeanOpts,3);
	  if (mean==1 && sums==1)
	    {
	      printf("ERROR: %s holds a mean (sdhdf_sum %s) of time-summed spectra, which cannot be calibrated.\n",inFile->fname,pargs);
	      printf("       Calibrate the files first, or time-average them with sdhdf_modify -Tav instead of -T\n");
	      exit(1);
	    }
	  if (mean==0 && sums==0)
	    {
	      printf("ERROR: %s holds a plain sum (sdhdf_sum %s) of time-averaged spectra, which cannot be calibrated.\n",inFile->fname,pargs);
	      printf("       Calibrate the files first, or use sdhdf_sum -divN\n");
	      exit(1);
	    }
	}
      else if (strcmp(proc,"sdhdf_calibrate")==0)
	sums=0;
    }
  return sums;
}


// ---- -pcm: PSRCHIVE polarimetric calibration model (bri00e19), applied in the receptor frame ----
static void pcm_mm(double complex A[2][2],double complex B[2][2],double complex out[2][2])
{
  int i,j;
  double complex t[2][2];
  for (i=0;i<2;i++) for (j=0;j<2;j++) t[i][j] = A[i][0]*B[0][j] + A[i][1]*B[1][j];
  for (i=0;i<2;i++) for (j=0;j<2;j++) out[i][j] = t[i][j];
}
static void pcm_dag(double complex A[2][2],double complex out[2][2])
{
  double complex t[2][2] = {{conj(A[0][0]),conj(A[1][0])},{conj(A[0][1]),conj(A[1][1])}};
  out[0][0]=t[0][0]; out[0][1]=t[0][1]; out[1][0]=t[1][0]; out[1][1]=t[1][1];
}
// The stabilised products (each divided by the measured noise-source product, i.e. assuming the
// noise source is AA = BB = AB = 1: 100% linear at 45 deg to the receptors) are multiplied by the
// noise source's actual products from the PCM, and the feed terms are then inverted:
//   noise source: C = B rho_cal B^dag, rho_cal from the PCM's (Q,U,V)/I;
//   feed (only with -pcmFeed): F = B J(b1) J(b2) J(r1) J(r2) B^dag, rho_sky = F^-1 rho F^-dag;
// B is the change from PSRCHIVE's basis to the receptors (feed angle -45 deg, as for the
// parallactic-angle rotation); the Jones forms follow sdhdf_formPCM_response (exp(b sigma_x),
// exp(b sigma_y), exp(i r sigma_x), exp(i r sigma_y)). The noise source is coupled after the feed.
// Tested (2026-11-02, B0521-365/B0537-441 tracks 2020-01-30 and 1934-638 rise-to-set 2021-06-16): the
// noise-source part removes the I -> AA-BB leakage (11-19% -> 1-2% at 3.8-4.0 GHz) and the U -> V
// phase error (V 2PA term 1.1 -> 0.1%). The feed terms change Q, U, V by <= 0.8% and the tests could
// not confirm their sign or where they act, so they are optional
static void pcm_correct(double q,double u,double v,double b1,double b2,double r1,double r2,int calOnly,
			float *aa,float *bb,float *rab,float *iab)
{
  double a = -45.0*M_PI/180.0, s = sin(a), c = cos(a);
  double complex B[2][2] = {{-I*s, I*c},{I*c, I*s}}, Bd[2][2];
  double complex rc[2][2] = {{0.5*(1+q), 0.5*(u - I*v)},{0.5*(u + I*v), 0.5*(1-q)}};
  double complex C[2][2], AB;
  pcm_dag(B,Bd);
  pcm_mm(B,rc,C); pcm_mm(C,Bd,C);
  {
    double complex F[2][2], Fi[2][2], Fid[2][2], det;
    AB = ((double)*rab + I*(double)*iab) * 2*C[1][0];
    double complex rho[2][2] = {{(double)*aa * 2*creal(C[0][0]), conj(AB)},{AB, (double)*bb * 2*creal(C[1][1])}};
    if (!calOnly)
      {
	double complex J4[2][2] = {{cosh(b1), sinh(b1)},{sinh(b1), cosh(b1)}};
	double complex J5[2][2] = {{cosh(b2), -I*sinh(b2)},{I*sinh(b2), cosh(b2)}};
	double complex J6[2][2] = {{cos(r1), I*sin(r1)},{I*sin(r1), cos(r1)}};
	double complex J7[2][2] = {{cos(r2), sin(r2)},{-sin(r2), cos(r2)}};
	pcm_mm(J4,J5,F); pcm_mm(F,J6,F); pcm_mm(F,J7,F);
	pcm_mm(B,F,F); pcm_mm(F,Bd,F);
	det = F[0][0]*F[1][1] - F[0][1]*F[1][0];
	Fi[0][0] =  F[1][1]/det; Fi[0][1] = -F[0][1]/det;
	Fi[1][0] = -F[1][0]/det; Fi[1][1] =  F[0][0]/det;
	pcm_dag(Fi,Fid);
	pcm_mm(Fi,rho,rho); pcm_mm(rho,Fid,rho);
      }
    *aa = creal(rho[0][0]); *bb = creal(rho[1][1]);
    *rab = creal(rho[1][0]); *iab = cimag(rho[1][0]);
  }
}


void processFile(char *fname,char *oname, int stabiliseType,int out_npol,char *fluxCalFile, int fluxCalMethod,int polCalMethod,int tcal,int verbose,char *args,double tdumpAstro,int setTdumpAstro,double tdumpCal,int nchanAstro,int setNchanAstro,int normCal,int normAstro,int applyOpacity)
{
  int timeSums;
  int ii,i,c,j,k,b;
  sdhdf_fileStruct *inFile,*outFile;
  int nbeam,npol,nchan,ndump,nchanFreq,load_nchanCal;
  int use_nchanCal;
  float *load_calFreq;
  float *load_calAA,*load_calBB,*load_calRe,*load_calIm;
  float **interpCoeff_AA,**interpCoeff_BB,**interpCoeff_Re,**interpCoeff_Im;
  float **interpCoeff_fluxCalAA,**interpCoeff_fluxCalBB;
  float *out_data;
  double *out_freq;
  double fitParams_aa[2],fitParams_bb[2],fitParams_re[2],fitParams_im[2];
  double fitParams_flux_aa[2],fitParams_flux_bb[2];
  double *fitX;
  double *fitY_aa;
  double *fitY_bb;
  double *fitY_re;
  double *fitY_im;
  int nFitParms=2;
  int nFitData;
  float final_aa,final_bb,final_rab,final_iab;
  float stabilised_aa,stabilised_bb,stabilised_rab,stabilised_iab;
  float cal_aa,cal_bb,cal_rab,cal_iab;
  float measured_aa,measured_bb,measured_rab,measured_iab;
  double freq;
  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes=0;
  int nFreqAttributes=0;
  int nFluxCalChan=0;
  double stabilise_normFactor;
  float *fluxCalFreq;
  float *fluxCalValAA,*fluxCalValBB;
  float fluxValAA,fluxValBB;
  float meanFluxValAA,meanFluxValBB;
  int meanFluxValN;
  float meanPolValAA,meanPolValBB,meanPolValRe,meanPolValIm;
  int meanPolValN;
  sdhdf_fluxCalibration *fluxCal;
  unsigned char *calValid;
  int nValid;
  double calChanBW;
  unsigned char *out_flag;

  double complex Jast[2][2];
  double complex rho[2][2];
  double paraAng;
  double complex R_feed_pa[2][2];
  double complex R_feed_pa_dag[2][2];
  double complex finalJ[2][2];
  double alpha = -45.0*M_PI/180.0; // FIX ME
  double fluxScale;
  char obsDir[1024];
  sdhdf_pcmStruct pcm;
  int usePcm = 0;


  
  FILE *debugOut1,*debugOut2;
  
  if (!(inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >inFile<\n");
      exit(1);
    }

  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >outFile<\n");
      exit(1);
    }

  
  sdhdf_initialiseFile(inFile);
  sdhdf_initialiseFile(outFile);
  
  sdhdf_openFile(fname,inFile,1);
  sdhdf_openFile(oname,outFile,3);
  sdhdf_loadMetaData(inFile);
  timeSums = dataAreTimeSums(inFile);
  if (timeSums==1)
    printf("The astronomy data are time-weighted sums (sdhdf_modify -T): dividing by the weights to form means before calibrating\n");

  nbeam = inFile->nBeam;
  sdhdf_allocateBeamMemory(outFile,nbeam);

  nFluxCalChan=0;
  fluxCal = (sdhdf_fluxCalibration *)malloc(sizeof(sdhdf_fluxCalibration)*MAX_POL_CAL_CHAN); //  Should change to MAX_FLUXCAL OR SIMILAR ** FIX ME
  sdhdf_getTelescopeDirName(inFile->primary[0].telescope,obsDir);
  if (tcal==0)
    sdhdf_loadFluxCal(fluxCal,&nFluxCalChan,obsDir,inFile->primary[0].rcvr,fluxCalFile,(float)(inFile->beam[0].bandData[0].astro_obsHeader[0].mjd + inFile->beam[0].bandData[0].astro_obsHeader[0].fractional_mjd)); 
  else
    sdhdf_loadTcal(fluxCal,&nFluxCalChan,obsDir,inFile->primary[0].rcvr,"tcal_noflag.dat");  // Note this is a text file -- FIX ME -- should make consistent with fluxcal
  if (pcmFileArg[0])
    {
      char pf[1024];
      strcpy(pf,pcmFileArg); // resolved per file for auto/nearest
      sdhdf_loadPCMmodel(&pcm,obsDir,inFile->primary[0].rcvr,pf,(float)(inFile->beam[0].bandData[0].astro_obsHeader[0].mjd + inFile->beam[0].bandData[0].astro_obsHeader[0].fractional_mjd));
      usePcm = 1;
    }
  
  // FIX ME: SHOULD KNOW IF DATA FLAGGED OR NOT HERE IN THE FLUX CAL
  // SHOULD SET FLAGS AT END TO SAY WHAT HAS NOT BEEN CORRECTLY FLAGGED
  
  if (verbose==2)
    {
      FILE *fout;
      fout = fopen("sdhdf_calibrate.fluxcalInput","w");
      for (i=0;i<nFluxCalChan;i++)
	fprintf(fout,"%d %g %g %g\n",i,fluxCal[i].freq,fluxCal[i].scalAA,fluxCal[i].scalBB);
      fclose(fout);
    }
  interpCoeff_fluxCalAA = (float **)malloc(sizeof(float *)*nFluxCalChan);
  interpCoeff_fluxCalBB = (float **)malloc(sizeof(float *)*nFluxCalChan);
  fluxCalFreq = (float *)malloc(sizeof(float)*nFluxCalChan); // This is a float not a double because of TKcmonot
  fluxCalValAA = (float *)malloc(sizeof(float)*nFluxCalChan);
  fluxCalValBB = (float *)malloc(sizeof(float)*nFluxCalChan);
  
  // Calibration channels with no valid value (e.g. excised for RFI: zero, or zero weight)
  // are left out of the interpolation and mean, and astronomy channels falling on them
  // are flagged. fluxCalFreq/ValAA/ValBB hold the nValid valid channels
  calValid = (unsigned char *)malloc(sizeof(unsigned char)*nFluxCalChan);
  nValid=0;
  for (i=0;i<nFluxCalChan;i++)
    {
      interpCoeff_fluxCalAA[i] = (float *)malloc(sizeof(float)*4);
      interpCoeff_fluxCalBB[i] = (float *)malloc(sizeof(float)*4);

      calValid[i] = (fluxCal[i].scalAA > 0 && fluxCal[i].scalBB > 0 && isfinite(fluxCal[i].scalAA) && isfinite(fluxCal[i].scalBB));
      if (calValid[i])
	{
	  fluxCalFreq[nValid]  = fluxCal[i].freq;
	  fluxCalValAA[nValid] = fluxCal[i].scalAA;
	  fluxCalValBB[nValid] = fluxCal[i].scalBB;
	  nValid++;
	}
    }
  printf("Calibration (%s): %d of %d channels valid; astronomy channels on the other %d will be flagged\n",
	 (tcal==1) ? "Tcal" : "flux cal",nValid,nFluxCalChan,nFluxCalChan-nValid);
  if (nValid < 2)
    {
      printf("ERROR: fewer than 2 valid calibration channels\n");
      exit(1);
    }
  calChanBW = fluxCal[1].freq - fluxCal[0].freq; // assumes equally spaced calibration channels
  TKcmonot(nValid,fluxCalFreq,fluxCalValAA,interpCoeff_fluxCalAA);
  TKcmonot(nValid,fluxCalFreq,fluxCalValBB,interpCoeff_fluxCalBB);

  //  for (freq=704;freq<4032;freq+=0.1)
  //    printf("fluxcalInterp: %g %g %g\n",freq,sdhdf_splineValue(freq,nFluxCalChan,fluxCalFreq,interpCoeff_fluxCalAA),sdhdf_splineValue(freq,nFluxCalChan,fluxCalFreq,interpCoeff_fluxCalBB));

  if (verbose==2)
    {
      debugOut1 = fopen("sdhdf_calibrate.interpolations","w");
    }
  printf("Complete interpolation\n");
  for (b=0;b<nbeam;b++)
    {
      for (j=0;j<inFile->beam[b].nBand;j++)
	{
	  printf("Processing band %d\n",j);
	  sdhdf_loadBandData(inFile,b,j,1);
	  nchan  = inFile->beam[b].bandHeader[j].nchan;
	  npol   = inFile->beam[b].bandHeader[j].npol;
	  ndump  = inFile->beam[b].bandHeader[j].ndump;
	  nchanFreq = inFile->beam[b].bandData[j].astro_data.nFreqDumps;
	  sdhdf_copyAttributes(inFile->beam[b].bandData[j].astro_obsHeaderAttr,inFile->beam[b].bandData[j].nAstro_obsHeaderAttributes,dataAttributes,&nDataAttributes);
	  sdhdf_copyAttributes(inFile->beam[b].bandData[j].astro_obsHeaderAttr_freq,inFile->beam[b].bandData[j].nAstro_obsHeaderAttributes_freq,freqAttributes,&nFreqAttributes);
	  // -tcal scales by the noise source temperature (K); otherwise by its flux density (Jy)
	  sdhdf_setAttributeString(dataAttributes,&nDataAttributes,"UNIT",(tcal==1) ? "K" : "Jy");

	  // SHOULD CHECK IF THE CAL IS ON OR OFF -- FIX ME

	  // Load in the noise source data
	  sdhdf_loadBandData(inFile,b,j,2);
	  sdhdf_loadBandData(inFile,b,j,3);
	  load_nchanCal = inFile->beam[b].calBandHeader[j].nchan;
	  printf("Loaded %d channels from the noise source\n",load_nchanCal);
	  load_calFreq = (float *)malloc(sizeof(float)*load_nchanCal);
	  load_calAA = (float *)malloc(sizeof(float)*load_nchanCal);
	  load_calBB = (float *)malloc(sizeof(float)*load_nchanCal);
	  load_calRe = (float *)malloc(sizeof(float)*load_nchanCal);
	  load_calIm = (float *)malloc(sizeof(float)*load_nchanCal);

	  interpCoeff_AA = (float **)malloc(sizeof(float *)*load_nchanCal);
	  interpCoeff_BB = (float **)malloc(sizeof(float *)*load_nchanCal);
	  interpCoeff_Re = (float **)malloc(sizeof(float *)*load_nchanCal);
	  interpCoeff_Im = (float **)malloc(sizeof(float *)*load_nchanCal);
	  for (k=0;k<load_nchanCal;k++)
	    {
	      interpCoeff_AA[k] = (float *)malloc(sizeof(float)*4);
	      interpCoeff_BB[k] = (float *)malloc(sizeof(float)*4);
	      interpCoeff_Re[k] = (float *)malloc(sizeof(float)*4);
	      interpCoeff_Im[k] = (float *)malloc(sizeof(float)*4);
	    }

	  fitX = (double *)malloc(sizeof(double)*load_nchanCal);
	  fitY_aa = (double *)malloc(sizeof(double)*load_nchanCal);
	  fitY_bb = (double *)malloc(sizeof(double)*load_nchanCal);
	  fitY_re = (double *)malloc(sizeof(double)*load_nchanCal);
	  fitY_im = (double *)malloc(sizeof(double)*load_nchanCal);
	  
	  // Note this averages the noise source in the entire observation
	  sdhdf_noiseSourceOnOff(inFile,b,j,load_calFreq,load_calAA,load_calBB,load_calRe,load_calIm);
	  int calUnusable = 0;
	  if (calFlag && 4*cleanNoiseSource(inFile,b,j,load_calFreq,load_calAA,load_calBB,load_calRe,load_calIm,load_nchanCal) < load_nchanCal)
	    {
	      printf("WARNING: %s %s: fewer than a quarter of the noise source channels are good - the band is flagged\n",fname,inFile->beam[b].bandHeader[j].label);
	      calUnusable = 1;
	    }
	  nFitData=0; 
	  for (k=0;k<load_nchanCal;k++)
	    {
	      printf("checking %g %g %g\n",load_calFreq[k],inFile->beam[b].bandData[j].astro_data.freq[0] , inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1]);
	      if (load_calFreq[k] >= inFile->beam[b].bandData[j].astro_data.freq[0] &&
		  load_calFreq[k] <= inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1])
		{
		  fitX[nFitData] = load_calFreq[k];
		  fitY_aa[nFitData] = load_calAA[k];
		  fitY_bb[nFitData] = load_calBB[k];
		  fitY_re[nFitData] = load_calRe[k];
		  fitY_im[nFitData] = load_calIm[k];
		  printf("Fit values = %g %g %g %g %g\n",fitX[nFitData],fitY_aa[nFitData],fitY_bb[nFitData],fitY_re[nFitData],fitY_im[nFitData]);
		  nFitData++;
		}
	    }
	  printf("Number of data points from the noise source in the fit = %d\n",nFitData);
	  TKleastSquares_svd_noErr(fitX,fitY_aa,nFitData,fitParams_aa,2,TKfitPoly);
	  TKleastSquares_svd_noErr(fitX,fitY_bb,nFitData,fitParams_bb,2,TKfitPoly);
	  TKleastSquares_svd_noErr(fitX,fitY_re,nFitData,fitParams_re,2,TKfitPoly);
	  TKleastSquares_svd_noErr(fitX,fitY_im,nFitData,fitParams_im,2,TKfitPoly);
	  printf("Fit = %g %g, %g %g, %g %g, %g %g\n",fitParams_aa[0],fitParams_aa[1],fitParams_bb[0],fitParams_bb[1],
		 fitParams_re[0],fitParams_re[1],fitParams_im[0],fitParams_im[1]);
	  
	    //	  for (k=0;k<load_nchanCal;k++)
	    //	    printf("MEASURECAL %g %g %g %g %g\n",load_calFreq[k],load_calAA[k],load_calBB[k],load_calRe[k],load_calIm[k]);
	  // NOTE: THIS INTERPOLATION INCLUDES ALL THE RFI! FIX ME
	  // EXTRACT_BAND SHOULD EXTRACT THE CAL AS WELL
	  // NEED TO CHECK THIS INTERPOLATION MORE

	  // Get mean fluxvalue in the relevant part of the band
	  meanFluxValAA = meanFluxValBB = 0;
	  meanFluxValN=0;
	  for (i=0;i<nValid;i++) // valid calibration channels only
	    {
	      //	      printf("Here with %g %g %g\n",fluxCalFreq[i],inFile->beam[b].bandData[j].astro_data.freq[0],inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1]);
	      if (fluxCalFreq[i] > inFile->beam[b].bandData[j].astro_data.freq[0] &&
		  fluxCalFreq[i] < inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1])
		{
		  meanFluxValAA += fluxCalValAA[i];
		  meanFluxValBB += fluxCalValBB[i];
		  meanFluxValN++;
		}
	    }

	  meanFluxValAA /= (double)meanFluxValN;
	  meanFluxValBB /= (double)meanFluxValN;
	  printf("Mean flux value for AA/BB = %g, %g, number of entries = %d\n",meanFluxValAA,meanFluxValBB,meanFluxValN);
	  // -norm: data from before MJD 59416 (2021-07-21) are not normalised by the number of hits,
	  // so the astronomy spectra and the noise-source spectra are on different scales:
	  // astronomy = noise source x 1/[(nchan_astro/nchan_cal) (1/nbin_cal) (tdump_cal/tdump_astro)]
	  // (checked on 2021-06-16 UWL data: astronomy / mean(cal on, cal off) equals this to 0.1%).
	  // The flux scale is multiplied by that factor for every -fluxcalMethod. nchan_astro and
	  // tdump_astro default to the file's own; give the original values (-nchanAstro,
	  // -tdumpAstro) if the file was averaged in frequency or time before calibrating
	  double normFactor = 1.0;
	  if ((normAstro == 1 || normCal==1))
	    {
	      int nbinCal = 32; // the noise-source profile has 32 phase bins (Medusa)
	      int nchanCal = inFile->beam[b].calBandHeader[j].nchan;
	      double tdumpCal = inFile->beam[b].calBandHeader[j].dtime;
	      int nchanUse = setNchanAstro ? nchanAstro : inFile->beam[b].bandHeader[j].nchan;
	      double tdumpUse = setTdumpAstro ? tdumpAstro : inFile->beam[b].bandHeader[j].dtime;
	      if (timeSums==1 && !setTdumpAstro && !normMeasured)
		printf("WARNING: %s: -norm on time-summed data: give the original dump time with -tdumpAstro\n",fname);
	      normFactor = (double)nchanUse/(double)nchanCal * 1.0/(double)nbinCal * tdumpCal/tdumpUse;
	      if (normMeasured)
		{
		  double mf = sdhdf_measuredNormFactor(inFile,b,j,timeSums);
		  if (mf > 0)
		    {
		      printf("-normMeasured %s %s: measured mean(cal on,off)/astronomy = %.5g (formula %.5g): flux scale x %.5g\n",
			     fname,inFile->beam[b].bandHeader[j].label,mf,normFactor,mf);
		      normFactor = mf;
		    }
		  else
		    printf("WARNING: -normMeasured %s %s: cannot measure the factor - using the formula (%.5g)\n",
			   fname,inFile->beam[b].bandHeader[j].label,normFactor);
		}
	      else
		printf("-norm %s %s: nchan %d/%d, dump %g/%g s, %d bins: flux scale x %.5g\n",fname,
		       inFile->beam[b].bandHeader[j].label,nchanUse,nchanCal,tdumpUse,tdumpCal,nbinCal,normFactor);
	    }
	  else if (inFile->beam[b].bandData[j].nAstro_obsHeader > 0 &&
		   inFile->beam[b].bandData[j].astro_obsHeader[0].mjd < 59416 &&
		   strcmp(inFile->primary[0].rcvr,"UWL")==0)
	    printf("WARNING: %s %s: data from before MJD 59416 are not normalised by the number of hits: use -norm for absolute values\n",
		   fname,inFile->beam[b].bandHeader[j].label);

	  // Get mean pol cal values in the relevant part of the band
	  meanPolValAA = meanPolValBB = meanPolValRe = meanPolValIm = 0;
	  meanPolValN=0;
      	  for (i=0;i<load_nchanCal;i++)
	    {
	      //	      printf("Here with %g %g %g\n",fluxCalFreq[i],inFile->beam[b].bandData[j].astro_data.freq[0],inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1]);
	      if (load_calFreq[i] > inFile->beam[b].bandData[j].astro_data.freq[0] &&
		  load_calFreq[i] < inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1])
		{
		  printf("Using %g %g %g %g %g %d %d %d\n",load_calFreq[i],load_calAA[i],load_calBB[i],load_calRe[i],load_calIm[i],i,inFile->beam[b].calBandHeader[j].nchan,load_nchanCal);
		  meanPolValAA += load_calAA[i];
		  meanPolValBB += load_calBB[i];
		  meanPolValRe += load_calRe[i];
		  meanPolValIm += load_calIm[i];
		  meanPolValN++;
		}
	    }
	  meanPolValAA /= (double)meanPolValN;
	  meanPolValBB /= (double)meanPolValN;
	  meanPolValRe /= (double)meanPolValN;
	  meanPolValIm /= (double)meanPolValN;
	  printf("pol values mean = %g, %g, %g, %g from %d points\n",meanPolValAA,meanPolValBB,meanPolValRe,meanPolValIm,meanPolValN);

	  // Coherence of the noise source between the two pols, median over the in-band cal channels.
	  // Normally ~0.99; ~0 when the cross-pol data are corrupt. Then |AB_cal|^2 ~ 0 blows up the
	  // stabilised cross terms and the feed rotation turns them into large opposite errors in AA and BB
	  int crossBad = 0;
	  {
	    float *coh = (float *)malloc(sizeof(float)*load_nchanCal);
	    int nCoh = 0;
	    for (i=0;i<load_nchanCal;i++)
	      {
		if (load_calFreq[i] > inFile->beam[b].bandData[j].astro_data.freq[0] &&
		    load_calFreq[i] < inFile->beam[b].bandData[j].astro_data.freq[inFile->beam[b].bandHeader[j].nchan-1] &&
		    load_calAA[i] > 0 && load_calBB[i] > 0)
		  coh[nCoh++] = sqrt(pow(load_calRe[i],2)+pow(load_calIm[i],2))/sqrt(load_calAA[i]*load_calBB[i]);
	      }
	    if (nCoh > 0)
	      {
		float medCoh;
		qsort(coh,nCoh,sizeof(float),cmpFloat);
		medCoh = (nCoh%2) ? coh[nCoh/2] : 0.5*(coh[nCoh/2-1]+coh[nCoh/2]);
		printf("Noise source cross-term coherence (median of %d channels) = %.4f\n",nCoh,medCoh);
		if (medCoh < crossCohMin)
		  {
		    if (forceCross)
		      printf("WARNING: %s %s: noise source cross-term coherence %.4f < %g, but used (-forceCross): per-pol AA/BB and the cross terms will be wrong\n",
			     fname,inFile->beam[b].bandHeader[j].label,medCoh,crossCohMin);
		    else
		      {
			crossBad = 1;
			printf("WARNING: %s %s: noise source cross-term coherence %.4f < %g: cross terms not used, cross-pol outputs set to 0 (AA+BB unaffected)\n",
			       fname,inFile->beam[b].bandHeader[j].label,medCoh,crossCohMin);
		      }
		  }
	      }
	    free(coh);
	  }
	  TKcmonot(load_nchanCal,load_calFreq,load_calAA,interpCoeff_AA);
	  TKcmonot(load_nchanCal,load_calFreq,load_calBB,interpCoeff_BB);
	  TKcmonot(load_nchanCal,load_calFreq,load_calRe,interpCoeff_Re);
	  TKcmonot(load_nchanCal,load_calFreq,load_calIm,interpCoeff_Im);

	  
	  
	  if (verbose==1 && j==0)
	    {
	      for (freq=load_calFreq[0];freq<load_calFreq[load_nchanCal-1];freq+=0.1)
		printf("Using noise source: %g %g %g %g %g\n",freq,sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_AA),sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_BB),sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_Re),sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_Im));
	      //	      for (k=0;k<use_nchanCal;k++)
		//
	    }

	  out_freq  = (double *)malloc(sizeof(double)*nchan*nchanFreq);
	  out_data  = (float *)calloc(sizeof(float),nchan*npol*ndump);
	  // Output flags: the input flags plus channels with no valid calibration (set below)
	  out_flag  = (unsigned char *)malloc(sizeof(unsigned char)*nchan*ndump);
	  memcpy(out_flag,inFile->beam[b].bandData[j].astro_data.flag,sizeof(unsigned char)*nchan*ndump);
	  if (calUnusable) memset(out_flag,1,sizeof(unsigned char)*nchan*ndump);
	  	  
	  // -opacity summary for this band: range of the factor and of the weather used
	  double opMin=1e30,opMax=-1e30,elMin=1e30,elMax=-1e30,tMin=1e30,tMax=-1e30,pMin=1e30,pMax=-1e30,hMin=1e30,hMax=-1e30;
	  int opUsed=0,opSkipped=0;
	  for (k=0;k<inFile->beam[b].bandHeader[j].ndump;k++)
	    {
	      double opacityCorrection = 1.0;

	      if (applyOpacity==1)
		{
		  double elDeg    = inFile->beam[b].bandData[j].astro_obsHeader[k].el;
		  double tempC    = inFile->beam[b].bandData[j].astro_obsHeader[k].temperature;
		  double pressHpa = inFile->beam[b].bandData[j].astro_obsHeader[k].pressure;
		  double humidPct = inFile->beam[b].bandData[j].astro_obsHeader[k].relHumidity;

		  // In practice weather is often only recorded against calibration-scan
		  // dumps, not every astro dump (confirmed against real UWL data) --
		  // fall back to the cal scan's weather, which changes slowly enough
		  // over a scan to still be representative. Elevation still comes from
		  // the astro dump itself, since that tracks the actual pointing.
		  if ((tempC==-1 || pressHpa==-1 || humidPct==-1) && inFile->beam[b].bandData[j].nCal_obsHeader>0)
		    {
		      tempC    = inFile->beam[b].bandData[j].cal_obsHeader[0].temperature;
		      pressHpa = inFile->beam[b].bandData[j].cal_obsHeader[0].pressure;
		      humidPct = inFile->beam[b].bandData[j].cal_obsHeader[0].relHumidity;
		    }

		  // -1 = field not available anywhere for this band (e.g. older SDHDF
		  // file without weather data); sdhdfProc_metadata.c already warned
		  // once per band when loading, so just silently skip here.
		  // pressure > 100 hPa: weather that is missing but written as 0 is not used either
		  if (tempC != -1 && pressHpa > 100 && humidPct >= 0 && humidPct <= 100 && elDeg > 0)
		    {
		      opacityCorrection = sdhdf_opacity_correctionFactor(inFile->beam[b].bandHeader[j].fc,elDeg,tempC,pressHpa,humidPct);
		      opUsed++;
		      if (opacityCorrection < opMin) opMin = opacityCorrection;
		      if (opacityCorrection > opMax) opMax = opacityCorrection;
		      if (elDeg < elMin) elMin = elDeg;
		      if (elDeg > elMax) elMax = elDeg;
		      if (tempC < tMin) tMin = tempC;
		      if (tempC > tMax) tMax = tempC;
		      if (pressHpa < pMin) pMin = pressHpa;
		      if (pressHpa > pMax) pMax = pressHpa;
		      if (humidPct < hMin) hMin = humidPct;
		      if (humidPct > hMax) hMax = humidPct;
		    }
		  else
		    opSkipped++;
		}

	      for (ii=0;ii<nchan;ii++)
		{
		  freq = inFile->beam[b].bandData[j].astro_data.freq[k*nchan+ii];
		  final_aa = final_bb = final_rab = final_iab = 0;
		  out_freq[k*nchan+ii] = freq;  // NOTE: Assuming that the frequency is constant in all bands - not true if Doppler corrected -- FIX ME

		  measured_aa = inFile->beam[b].bandData[j].astro_data.pol1[ii+k*nchan];
		  measured_bb = inFile->beam[b].bandData[j].astro_data.pol2[ii+k*nchan];
		  measured_rab = inFile->beam[b].bandData[j].astro_data.pol3[ii+k*nchan];
		  measured_iab = inFile->beam[b].bandData[j].astro_data.pol4[ii+k*nchan];
		  if (timeSums==1)
		    {
		      float w = inFile->beam[b].bandData[j].astro_data.dataWeights[ii+k*nchan];
		      if (w > 0)
			{measured_aa /= w; measured_bb /= w; measured_rab /= w; measured_iab /= w;}
		      else
			measured_aa = measured_bb = measured_rab = measured_iab = 0;
		    }

		  if (polCalMethod == 0) // Take closest value
		    {
		      int iCal;
		      iCal = (int)((freq - load_calFreq[0])/(load_calFreq[1]-load_calFreq[0])+0.5); // Assuming equally spaced cal sampling
		      if (iCal < 0) iCal = 0;
		      else if (iCal >= load_nchanCal) iCal = load_nchanCal-1;
		      cal_aa = load_calAA[iCal];
		      cal_bb = load_calBB[iCal];
		      cal_rab = load_calRe[iCal];
		      cal_iab = load_calIm[iCal];
		    }
		  else if (polCalMethod==1)
		    {
		      cal_aa  = sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_AA);
		      cal_bb  = sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_BB);
		      cal_rab = sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_Re);
		      cal_iab = sdhdf_splineValue(freq,load_nchanCal,load_calFreq,interpCoeff_Im);
		      //		      printf("pol calibration solution %g %g %g %g [1]\n",cal_aa,cal_bb,cal_rab,cal_iab);
		    }
		  else if (polCalMethod==2)
		    {
		      cal_aa = meanPolValAA;
		      cal_bb = meanPolValBB;
		      cal_rab = meanPolValRe;
		      cal_iab = meanPolValIm;
		      //		      printf("pol calibration solution %g %g %g %g [2]\n",cal_aa,cal_bb,cal_rab,cal_iab);
		    }
		  else if (polCalMethod==3)
		    {
		      cal_aa = fitParams_aa[0] + fitParams_aa[1]*freq;
		      cal_bb = fitParams_bb[0] + fitParams_bb[1]*freq;
		      cal_rab = fitParams_re[0] + fitParams_re[1]*freq;
		      cal_iab = fitParams_im[0] + fitParams_im[1]*freq;
		    }
		    
		  //		  printf("testCAL: %g %g\n",freq,(pow(cal_rab,2)+pow(cal_iab,2))/cal_aa/cal_bb);
		  
		  // Stabilise the data set using the noise source		  
		  if (stabiliseType==1 || stabiliseType == 2 || crossBad)
		    {
		      stabilised_aa = measured_aa/cal_aa;
		      stabilised_bb = measured_bb/cal_bb;
		    }
		  else if (stabiliseType==3) // Using gain from AB (not with unusable cross terms: above)
		    {
		      stabilised_aa = measured_aa*cal_bb/(pow(cal_rab,2)+pow(cal_iab,2));
		      stabilised_bb = measured_bb*cal_aa/(pow(cal_rab,2)+pow(cal_iab,2));
		    }
		  // SHOULD CHECK |AB_cal|^2 = AA_cal*BB_cal *** DO THIS ****
		  if (stabiliseType==1  || stabiliseType==3) // Not assuming perfect correlation of the cal
		    stabilise_normFactor = (pow(cal_rab,2)+pow(cal_iab,2));
		  else if (stabiliseType==2)
		    stabilise_normFactor = sqrt(pow(cal_rab,2)+pow(cal_iab,2))*sqrt(cal_aa*cal_bb);
		  else
		    stabilise_normFactor = 1;
		  
		  stabilised_rab = (measured_rab*cal_rab + measured_iab*cal_iab)/stabilise_normFactor;
		  stabilised_iab = (measured_iab*cal_rab - measured_rab*cal_iab)/stabilise_normFactor;
		  if (crossBad) // no usable cross terms: rotate AA and BB alone
		    stabilised_rab = stabilised_iab = 0;

		  {
		    // The calibration channel this frequency falls in: flag the astronomy
		    // channel if that calibration channel has no valid value
		    int iCal = (int)floor((freq - fluxCal[0].freq)/calChanBW + 0.5); // Assuming equally spaced cal sampling
		    if (iCal >= 0 && iCal < nFluxCalChan && !calValid[iCal])
		      out_flag[ii+k*nchan] = 1;
		    if (fluxCalMethod == 0) // Take closest value
		      {
			if (iCal < 0) iCal = 0;
			if (iCal >= nFluxCalChan) iCal = nFluxCalChan-1;
			fluxValAA = fluxCal[iCal].scalAA;
			fluxValBB = fluxCal[iCal].scalBB;
		      }
		  }
		  if (fluxCalMethod==1)
		    {
		      fluxValAA = sdhdf_splineValue(freq,nValid,fluxCalFreq,interpCoeff_fluxCalAA);
		      fluxValBB = sdhdf_splineValue(freq,nValid,fluxCalFreq,interpCoeff_fluxCalBB);
		    }
		  else if (fluxCalMethod==2)
		    {
		      fluxValAA = meanFluxValAA;
		      fluxValBB = meanFluxValBB;
		    }
		  fluxScale = (fluxValAA + fluxValBB) * opacityCorrection * normFactor;
		  if (verbose==2)
		    {
		      fprintf(debugOut1,"%.6f %g %g %g %g %g %g\n",freq,fluxValAA,fluxValBB,cal_aa,cal_bb,cal_rab,cal_iab);
		    }
		  if (usePcm && !crossBad)
		    {
		      double pq,pu,pv,b1,b2,r1,r2;
		      sdhdf_pcmAt(&pcm,freq,&pq,&pu,&pv,&b1,&b2,&r1,&r2);
		      pcm_correct(pq,pu,pv,b1,b2,r1,r2,!pcmFeed,&stabilised_aa,&stabilised_bb,&stabilised_rab,&stabilised_iab);
		    }
		  // Form Jones matrix
		  sdhdf_complex_matrix_2x2(rho,stabilised_aa,stabilised_rab-I*stabilised_iab,
					   stabilised_rab+I*stabilised_iab,stabilised_bb);
		  
		  paraAng = inFile->beam[b].bandData[j].astro_obsHeader[k].paraAngle * M_PI/180.0;
		  sdhdf_complex_matrix_2x2(R_feed_pa,
					   I*sin(alpha+paraAng),
					   -I*cos(alpha+paraAng),
					   -I*cos(alpha+paraAng),
					   -I*sin(alpha+paraAng));
		  sdhdf_complex_matrix_2x2_dagger(R_feed_pa,R_feed_pa_dag);
		  sdhdf_copy_complex_matrix_2x2(finalJ,R_feed_pa);
		  sdhdf_multiply_complex_matrix_2x2(finalJ,rho);
		  sdhdf_multiply_complex_matrix_2x2(finalJ,R_feed_pa_dag);

		  final_aa  = fluxScale*creal(finalJ[0][0]);
		  final_bb  = fluxScale*creal(finalJ[1][1]);
		  final_rab = fluxScale*creal(finalJ[1][0]);
		  final_iab = fluxScale*cimag(finalJ[0][1]);
		  if (crossBad)
		    final_rab = final_iab = 0;
		  
		  out_data[ii+nchan*k*npol]         = final_aa;
		  out_data[ii+nchan*k*npol+nchan]   = final_bb;
		  out_data[ii+nchan*k*npol+2*nchan] = final_rab;
		  out_data[ii+nchan*k*npol+3*nchan] = final_iab;	      
		}
	    }
       
	  if (applyOpacity==1)
	    {
	      if (opUsed > 0)
		printf("Opacity %s %s: factor %.4f-%.4f (El %.1f-%.1f deg, T %.1f-%.1f C, P %.1f-%.1f hPa, RH %.0f-%.0f%%)%s\n",
		       fname,inFile->beam[b].bandHeader[j].label,opMin,opMax,elMin,elMax,tMin,tMax,pMin,pMax,hMin,hMax,
		       opSkipped ? " -- some dumps without weather: not corrected" : "");
	      else
		printf("Opacity %s %s: no weather in the file: not corrected\n",fname,inFile->beam[b].bandHeader[j].label);
	    }
	  // Do the calibration
	  sdhdf_writeSpectrumData(outFile,inFile->beamHeader[b].label,inFile->beam[b].bandHeader[j].label,b,j, out_data,out_freq,ndump,nchan,1,npol,ndump,0,dataAttributes,nDataAttributes,freqAttributes,nFreqAttributes);	  
	  sdhdf_releaseBandData(inFile,b,j,1); 		      
	
	  
	  // Written here so that sdhdf_copyRemainder() does not copy the input flags over them
	  sdhdf_writeFlags(outFile,b,j,out_flag,nchan,ndump,inFile->beamHeader[b].label,inFile->beam[b].bandHeader[j].label);
	  free(out_flag);
	  free(out_freq);
	  free(out_data);
	  free(load_calFreq);
	  free(load_calAA);
	  free(load_calBB);
	  free(load_calRe);
	  free(load_calIm);
	  //
	  for (k=0;k<load_nchanCal;k++)
	    {
	      free(interpCoeff_AA[k]);
	      free(interpCoeff_BB[k]);
	      free(interpCoeff_Re[k]);
	      free(interpCoeff_Im[k]); 
	    }
	  free(fitX);
	  free(fitY_aa);
	  free(fitY_bb);
	  free(fitY_re);
	  free(fitY_im);
	  free(interpCoeff_AA);
	  free(interpCoeff_BB);
	  free(interpCoeff_Re);
	  free(interpCoeff_Im); 	  
	}
    }
  if (verbose==2)
    fclose(debugOut1);

  sdhdf_addHistory(inFile->history,inFile->nHistory,"sdhdf_calibrate","INSPECTA software for polarisation and flux calibration",args);
  inFile->nHistory++;

  sdhdf_writeHistory(outFile,inFile->history,inFile->nHistory);
  sdhdf_copyRemainder(inFile,outFile,0);
  
  sdhdf_closeFile(inFile);
  sdhdf_closeFile(outFile);


  for (i=0;i<nFluxCalChan;i++)
    {
      free(interpCoeff_fluxCalAA[i]);
      free(interpCoeff_fluxCalBB[i]);
    }

  free(interpCoeff_fluxCalAA);
  free(interpCoeff_fluxCalBB);

  
  free(inFile); free(outFile);
  free(fluxCal);
  if (usePcm) free(pcm.freq);
  free(calValid);
  free(fluxCalFreq); free(fluxCalValAA); free(fluxCalValBB);
}

