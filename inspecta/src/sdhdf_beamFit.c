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
// Beam widths, pointing offsets and efficiencies from cross scans (spot scans) across a
// bright continuum source. Batch, non-interactive (cf. sdhdf_pointing).
//
// For each scan file and band: the continuum level of every scanning dump (robust
// average over the chosen channels), converted to K with the switched noise source, is
// fitted with a Gaussian on a sloped baseline against the offset from the source along
// the scan. When an EW and an NS scan of the same band are given, a summary combines
// them: FWHM in RA and Dec, pointing offsets, peak antenna temperature corrected for the
// offset across each scan, main beam solid angle and, with the source flux density,
// gain (K/Jy), aperture and main beam efficiencies, Tsys and SEFD.
//
// Usage:
// sdhdf_beamFit [options] <scan files>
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
#define MAX_SCANS 1024
#define NBLOCK 256              // channel blocks for the robust per-dump average
#define MAX_POL_CAL_CHAN 4096   // as in sdhdf_calibrate.c

typedef struct {
  char fname[MAX_STRLEN];
  char source[MAX_STRLEN];
  char band[64];
  double freq;            // band centre (MHz) of the averaged channels
  int ns;                 // 0 = EW (RA) scan, 1 = NS (Dec) scan
  double cross;           // mean offset across the scan (arcmin)
  double el;              // mean elevation (deg)
  int haveCal;            // 1 = in K, 0 = in counts
  int npts;
  int ok[2];
  double par[2][5];       // amplitude, centre (arcmin), FWHM (arcmin), baseline, slope
  double err[2][5];
  double rms[2];
} scanFitStruct;

void help()
{
  printf("\nsdhdf_beamFit:    %s\n",VNUM);
  printf("INSPECTA version: %s\n",SOFTWARE_VER);
  printf("Beam widths, pointing offsets and efficiencies from cross scans across a continuum source\n");
  printf("\nCommand line arguments:\n\n");
  printf("-h                This help\n");
  printf("-fr <f0> <f1>     Average channels between f0 and f1 MHz (default: the central 90%% of each band)\n");
  printf("-flux <Jy>        Source flux density (default: the 1934-638/0407-658 model at the band centre).\n");
  printf("                  Needed for the gain, efficiencies and SEFD\n");
  printf("-diameter <m>     Telescope diameter for the efficiencies (default 64)\n");
  printf("-allDumps         Fit every dump (default: only dumps with FSTAT 2 or 3, ramping/scanning, if recorded)\n");
  printf("-o <file>         Also write the results to this file\n");
  printf("\nInput: one file per scan (all bands in each file are fitted). The scan direction is found from\n");
  printf("the positions. The continuum level is converted to K with the noise source (Tcal as for\n");
  printf("sdhdf_calibrate -tcal); without noise source data it stays in counts and no efficiencies are given.\n");
  printf("\nModel: T(x) = A exp(-4 ln2 (x-x0)^2/FWHM^2) + b0 + b1 (x-x0)\n");
  printf("\nExample:\n\n");
  printf("sdhdf_beamFit uwl_220916_220704_2.hdf uwl_220916_220944_2.hdf\n");
  exit(1);
}

double hmsToDeg(char *s,int isRA)
{
  double a=0,b=0,c=0,sign=1;
  char *p = s;
  while (*p==' ') p++;
  if (*p=='-') {sign=-1; p++;}
  else if (*p=='+') p++;
  sscanf(p,"%lf:%lf:%lf",&a,&b,&c);
  return sign*(a + b/60.0 + c/3600.0)*(isRA ? 15.0 : 1.0);
}

// Read one member of a compound dataset (e.g. FSTAT of obs_params) as doubles.
// Returns 0 if the dataset or member does not exist
int readCompoundDouble(hid_t fileID,char *dsetName,char *member,double *out,int n)
{
  hid_t dset,ftype,mtype;
  int ok=0;
  H5Eset_auto2(H5E_DEFAULT,NULL,NULL);
  dset = H5Dopen2(fileID,dsetName,H5P_DEFAULT);
  if (dset < 0) return 0;
  ftype = H5Dget_type(dset);
  if (H5Tget_member_index(ftype,member) >= 0)
    {
      mtype = H5Tcreate(H5T_COMPOUND,sizeof(double));
      H5Tinsert(mtype,member,0,H5T_NATIVE_DOUBLE);
      ok = (H5Dread(dset,mtype,H5S_ALL,H5S_ALL,H5P_DEFAULT,out) >= 0);
      H5Tclose(mtype);
    }
  H5Tclose(ftype);
  H5Dclose(dset);
  return ok;
}

// Read one string member of the first row of a compound dataset (e.g. RA of beam_params)
int readCompoundString(hid_t fileID,char *dsetName,char *member,char *out,int maxLen)
{
  hid_t dset,ftype,stype,mtype,space,mspace;
  hsize_t one=1,start=0;
  int idx,ok=0;
  size_t size;
  char *buf;

  H5Eset_auto2(H5E_DEFAULT,NULL,NULL);
  dset = H5Dopen2(fileID,dsetName,H5P_DEFAULT);
  if (dset < 0) return 0;
  ftype = H5Dget_type(dset);
  idx = H5Tget_member_index(ftype,member);
  if (idx >= 0)
    {
      stype = H5Tget_member_type(ftype,idx);
      size  = H5Tget_size(stype);
      buf   = (char *)calloc(size+1,1);
      mtype = H5Tcreate(H5T_COMPOUND,size);
      H5Tinsert(mtype,member,0,stype);
      space = H5Dget_space(dset);
      H5Sselect_hyperslab(space,H5S_SELECT_SET,&start,NULL,&one,NULL);
      mspace = H5Screate_simple(1,&one,NULL);
      if (H5Dread(dset,mtype,mspace,space,H5P_DEFAULT,buf) >= 0)
	{
	  snprintf(out,maxLen,"%s",buf);
	  ok=1;
	}
      H5Sclose(mspace); H5Sclose(space); H5Tclose(mtype); H5Tclose(stype);
      free(buf);
    }
  H5Tclose(ftype);
  H5Dclose(dset);
  return ok;
}

int compareDouble(const void *a,const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

double medianD(double *v,int n)
{
  qsort(v,n,sizeof(double),compareDouble);
  return (n%2==1) ? v[n/2] : 0.5*(v[n/2-1]+v[n/2]);
}

// Continuum level of each dump for pols AA (out[0]) and BB (out[1]) over channels
// ch0..ch1: unflagged channel means in NBLOCK blocks, then the median of the blocks
// (robust to narrow RFI). Reads the data dump by dump (4- or 5-dimensional data sets)
int dumpLevels(sdhdf_fileStruct *inFile,int b,int i,int ch0,int ch1,int ndump,double *out[2])
{
  char name[MAX_STRLEN],fname[MAX_STRLEN];
  hid_t dset,space,mspace,fdset=-1,fspace=-1,fmspace=-1;
  hsize_t dims[5],start[5],count[5],fdims[2],fstart[2],fcount[2],mdim;
  int ndims,d,p,k,nch = ch1-ch0+1,nFlagRows=0;
  float *buf = (float *)malloc(sizeof(float)*2*nch);
  unsigned char *flag = (unsigned char *)calloc(nch,1);
  double blk[NBLOCK];

  sprintf(name,"%s/%s/astronomy_data/data",inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label);
  dset  = H5Dopen2(inFile->fileID,name,H5P_DEFAULT);
  if (dset < 0) {free(buf); free(flag); return 0;}
  space = H5Dget_space(dset);
  ndims = H5Sget_simple_extent_dims(space,dims,NULL);
  if (ndims != 4 && ndims != 5)
    {printf("ERROR: unexpected %d-dimensional data in %s\n",ndims,name); exit(1);}
  mdim = 2*nch;
  mspace = H5Screate_simple(1,&mdim,NULL);

  sprintf(fname,"%s/%s/astronomy_data/flags",inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label);
  if (sdhdf_checkGroupExists(inFile,fname)==0)
    {
      fdset  = H5Dopen2(inFile->fileID,fname,H5P_DEFAULT);
      fspace = H5Dget_space(fdset);
      if (H5Sget_simple_extent_dims(fspace,fdims,NULL)==2) nFlagRows = fdims[0];
      fcount[0]=1; fcount[1]=nch;
      mdim = nch;
      fmspace = H5Screate_simple(1,&mdim,NULL);
    }

  for (d=0;d<ndump;d++)
    {
      // [dump, (beam,) pol, chan, bin]: AA and BB for channels ch0..ch1
      if (ndims==4)
	{start[0]=d; start[1]=0; start[2]=ch0; start[3]=0; count[0]=1; count[1]=2; count[2]=nch; count[3]=1;}
      else
	{start[0]=d; start[1]=0; start[2]=0; start[3]=ch0; start[4]=0; count[0]=1; count[1]=1; count[2]=2; count[3]=nch; count[4]=1;}
      H5Sselect_hyperslab(space,H5S_SELECT_SET,start,NULL,count,NULL);
      H5Dread(dset,H5T_NATIVE_FLOAT,mspace,space,H5P_DEFAULT,buf);
      if (nFlagRows > 0)
	{
	  fstart[0] = (nFlagRows > d) ? d : 0; fstart[1] = ch0;
	  H5Sselect_hyperslab(fspace,H5S_SELECT_SET,fstart,NULL,fcount,NULL);
	  H5Dread(fdset,H5T_NATIVE_UCHAR,fmspace,fspace,H5P_DEFAULT,flag);
	}
      for (p=0;p<2;p++)
	{
	  int nb=0,bk;
	  for (bk=0;bk<NBLOCK;bk++)
	    {
	      int k0 = (int)((long)bk*nch/NBLOCK), k1 = (int)((long)(bk+1)*nch/NBLOCK);
	      double s=0; int n=0;
	      for (k=k0;k<k1;k++)
		if (!flag[k] && isfinite(buf[p*nch+k])) {s += buf[p*nch+k]; n++;}
	      if (n > (k1-k0)/2) blk[nb++] = s/n;
	    }
	  out[p][d] = (nb > 0) ? medianD(blk,nb) : NAN;
	}
    }
  H5Sclose(mspace); H5Sclose(space); H5Dclose(dset);
  if (fdset >= 0) {H5Sclose(fmspace); H5Sclose(fspace); H5Dclose(fdset);}
  free(buf); free(flag);
  return 1;
}

double gaussLin(double x,const double *par,int obsNum)
{
  double u = x-par[1];
  return par[0]*exp(-4.0*M_LN2*u*u/(par[2]*par[2])) + par[3] + par[4]*u;
}

// Invert an n x n matrix in place (Gauss-Jordan). Returns 0 if singular
int invertMatrix(double a[5][5],int n)
{
  int i,j,k,piv[5];
  double inv[5][5];
  for (i=0;i<n;i++) for (j=0;j<n;j++) inv[i][j] = (i==j);
  for (i=0;i<n;i++)
    {
      int best=i;
      for (k=i+1;k<n;k++) if (fabs(a[k][i]) > fabs(a[best][i])) best=k;
      if (fabs(a[best][i]) < 1e-300) return 0;
      for (j=0;j<n;j++) {double t=a[i][j]; a[i][j]=a[best][j]; a[best][j]=t; t=inv[i][j]; inv[i][j]=inv[best][j]; inv[best][j]=t;}
      for (k=0;k<n;k++)
	{
	  double f;
	  if (k==i) continue;
	  f = a[k][i]/a[i][i];
	  for (j=0;j<n;j++) {a[k][j] -= f*a[i][j]; inv[k][j] -= f*inv[i][j];}
	}
      for (j=0;j<n;j++) inv[i][j] /= a[i][i];
      for (j=0;j<n;j++) a[i][j] /= a[i][i];
    }
  for (i=0;i<n;i++) for (j=0;j<n;j++) a[i][j] = inv[i][j];
  (void)piv;
  return 1;
}

// Fit gaussLin to (x,y) within |x - centre guess| < 2.5 FWHM guess. Parameter errors from the
// numerical Jacobian at the solution, scaled by the residual rms. Returns 0 on failure
int fitScan(double *x,double *y,int n,double fwhm0,double *par,double *err,double *rms)
{
  int i,j,k,m=0,imax=0;
  double *px = (double *)malloc(sizeof(double)*n),*py = (double *)malloc(sizeof(double)*n);
  double *tmp = (double *)malloc(sizeof(double)*n);
  double jtj[5][5],r2=0,ymax=-1e300;
  lm_status_struct status;
  lm_control_struct control = lm_control_double;
  control.maxcall = 1000;

  for (i=0;i<n;i++) if (isfinite(y[i]) && y[i] > ymax) {ymax=y[i]; imax=i;}
  for (i=0;i<n;i++)
    if (isfinite(y[i]) && fabs(x[i]-x[imax]) < 2.5*fwhm0) {px[m]=x[i]; py[m]=y[i]; m++;}
  if (m < 10) {free(px); free(py); free(tmp); return 0;}
  // Starting point: baseline from the outer parts of the window
  for (i=0,k=0;i<m;i++) if (fabs(px[i]-x[imax]) > 1.5*fwhm0) tmp[k++] = py[i];
  par[3] = (k > 0) ? medianD(tmp,k) : py[0];
  par[0] = ymax - par[3];
  par[1] = x[imax];
  par[2] = fwhm0;
  par[4] = 0;
  lmcurve_fit(5,par,m,px,py,gaussLin,&control,&status);
  par[2] = fabs(par[2]);

  for (i=0;i<m;i++) r2 += pow(py[i]-gaussLin(px[i],par,i),2);
  *rms = sqrt(r2/(m-5));
  for (j=0;j<5;j++) for (k=0;k<5;k++) jtj[j][k]=0;
  for (i=0;i<m;i++)
    {
      double g[5];
      for (j=0;j<5;j++)
	{
	  double pp[5],h = 1e-6*(fabs(par[j]) > 1e-12 ? fabs(par[j]) : 1.0);
	  memcpy(pp,par,sizeof(pp)); pp[j] += h;
	  g[j] = (gaussLin(px[i],pp,i)-gaussLin(px[i],par,i))/h;
	}
      for (j=0;j<5;j++) for (k=0;k<5;k++) jtj[j][k] += g[j]*g[k];
    }
  if (invertMatrix(jtj,5))
    for (j=0;j<5;j++) err[j] = (*rms)*sqrt(fabs(jtj[j][j]));
  else
    for (j=0;j<5;j++) err[j] = NAN;
  free(px); free(py); free(tmp);
  return (status.info >= 0 && par[0] > 0 && par[2] > 0.1*fwhm0 && par[2] < 5*fwhm0);
}

void out2(FILE *f1,FILE *f2,const char *fmt,...)
{
  va_list ap;
  va_start(ap,fmt); vfprintf(f1,fmt,ap); va_end(ap);
  if (f2) {va_start(ap,fmt); vfprintf(f2,fmt,ap); va_end(ap);}
}

int main(int argc,char *argv[])
{
  int i,j,k,b,p,d;
  char fname[MAX_FILES][MAX_STRLEN];
  int nFiles=0,nScan=0,allDumps=0;
  double fr0=-1,fr1=-1,fluxSet=-1,diameter=64.0;
  char outName[MAX_STRLEN]="";
  FILE *fout=NULL;
  sdhdf_fileStruct *inFile;
  scanFitStruct *scan = (scanFitStruct *)calloc(MAX_SCANS,sizeof(scanFitStruct));
  sdhdf_fluxCalibration *tcal = (sdhdf_fluxCalibration *)malloc(sizeof(sdhdf_fluxCalibration)*MAX_POL_CAL_CHAN);
  int nTcal=0;
  char obsDir[1024];

  if (argc==1) help();
  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-h")==0) help();
      else if (strcmp(argv[i],"-fr")==0) {sscanf(argv[++i],"%lf",&fr0); sscanf(argv[++i],"%lf",&fr1);}
      else if (strcmp(argv[i],"-flux")==0) sscanf(argv[++i],"%lf",&fluxSet);
      else if (strcmp(argv[i],"-diameter")==0) sscanf(argv[++i],"%lf",&diameter);
      else if (strcasecmp(argv[i],"-allDumps")==0) allDumps=1;
      else if (strcmp(argv[i],"-o")==0) strcpy(outName,argv[++i]);
      else if (argv[i][0]=='-') {printf("ERROR: unknown argument >%s<\n",argv[i]); exit(1);}
      else strcpy(fname[nFiles++],argv[i]);
    }
  if (nFiles==0) help();
  if (strlen(outName) > 0 && !(fout = fopen(outName,"w")))
    {printf("ERROR: unable to open %s\n",outName); exit(1);}
  inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct));

  out2(stdout,fout,"# sdhdf_beamFit %s: per-scan fits (offsets along/across the scan in arcmin from the source position)\n",VNUM);
  out2(stdout,fout,"# file band freq(MHz) scan pol FWHM(') err centre(') err peak err base slope rms unit npts cross(') el(deg)\n");
  for (j=0;j<nFiles;j++)
    {
      char raStr[64],decStr[64];
      double ra0,dec0;

      sdhdf_initialiseFile(inFile);
      if (sdhdf_openFile(fname[j],inFile,1)==-1)
	{printf("WARNING: unable to open %s - skipped\n",fname[j]); continue;}
      sdhdf_loadMetaData(inFile);
      if (readCompoundString(inFile->fileID,"metadata/beam_params","RA",raStr,64) &&
	  readCompoundString(inFile->fileID,"metadata/beam_params","DEC",decStr,64))
	{
	  ra0  = hmsToDeg(raStr,1);
	  dec0 = hmsToDeg(decStr,0);
	}
      else
	{
	  // SDHDF < 3.0 has no catalogue position: as pyspot does, use the scan centre, the
	  // median position of the scanning dumps (a cross scan sweeps symmetrically across
	  // the source). Offsets are then relative to the scan centre
	  int nd = inFile->beam[0].bandHeader[0].ndump,m=0;
	  double *fs = (double *)malloc(sizeof(double)*nd),*vr = (double *)malloc(sizeof(double)*nd),*vd = (double *)malloc(sizeof(double)*nd);
	  char dsName0[MAX_STRLEN];
	  int haveFs;
	  sprintf(dsName0,"%s/%s/metadata/obs_params",inFile->beamHeader[0].label,inFile->beam[0].bandHeader[0].label);
	  haveFs = (allDumps==0) && readCompoundDouble(inFile->fileID,dsName0,"FSTAT",fs,nd);
	  for (d=0;d<nd;d++)
	    {
	      sdhdf_obsParamsStruct *op = &(inFile->beam[0].bandData[0].astro_obsHeader[d]);
	      double dra = op->raDeg - inFile->beam[0].bandData[0].astro_obsHeader[0].raDeg;
	      if (haveFs && !(fs[d]==2 || fs[d]==3)) continue;
	      if (dra > 180) dra -= 360; else if (dra < -180) dra += 360; // RA relative to the first dump (wrap)
	      vr[m] = dra; vd[m] = op->decDeg; m++;
	    }
	  if (m==0)
	    {printf("WARNING: no source position or scanning dumps in %s - skipped\n",fname[j]); free(fs); free(vr); free(vd); sdhdf_closeFile(inFile); continue;}
	  ra0  = inFile->beam[0].bandData[0].astro_obsHeader[0].raDeg + medianD(vr,m);
	  dec0 = medianD(vd,m);
	  printf("NOTE: %s has no catalogue position: using the scan centre RA %.5f Dec %.5f deg (offsets relative to it)\n",fname[j],ra0,dec0);
	  free(fs); free(vr); free(vd);
	}
      // historyLog.dat: before MJD 59416 the astronomy and noise source data streams are not
      // normalised by the number of hits, so they are on different (~1000x) scales
      if (inFile->beam[0].bandData[0].astro_obsHeader[0].mjd < 59416)
	printf("WARNING: %s is from before MJD 59416 (astronomy and noise source data not normalised by hits): "
	       "temperatures, gain and efficiencies are not valid; beam widths and offsets are\n",fname[j]);
      if (nTcal==0)
	{
	  sdhdf_getTelescopeDirName(inFile->primary[0].telescope,obsDir);
	  sdhdf_loadTcal(tcal,&nTcal,obsDir,inFile->primary[0].rcvr,"tcal_noflag.dat");
	}

      for (b=0;b<inFile->nBeam;b++)
	{
	  for (i=0;i<inFile->beam[b].nBand;i++)
	    {
	      sdhdf_bandHeaderStruct *bh = &(inFile->beam[b].bandHeader[i]);
	      int ndump = bh->ndump, nchan = bh->nchan, ch0, ch1, n=0, use;
	      double lo,hi,fc,dfch,*lev[2],*fstat,*xs,*ys,kPerCount[2]={1,1};
	      double rangeEW,rangeNS,minA=1e30,maxA=-1e30,minB=1e30,maxB=-1e30,crossSum=0,elSum=0;
	      double *off_ew,*off_ns;
	      char dsName[MAX_STRLEN];
	      scanFitStruct *s;

	      if (nScan == MAX_SCANS) {printf("ERROR: more than %d scans\n",MAX_SCANS); exit(1);}
	      s = &scan[nScan];
	      // Channel range: frequencies are taken from the band header (low to high)
	      lo = fmin(bh->f0,bh->f1); hi = fmax(bh->f0,bh->f1); dfch = (hi-lo)/nchan;
	      if (fr0 > 0)
		{
		  if (fr1 < lo || fr0 > hi) continue; // range not in this band
		  ch0 = (int)fmax(0,floor((fr0-lo)/dfch)); ch1 = (int)fmin(nchan-1,ceil((fr1-lo)/dfch));
		}
	      else
		{ch0 = (int)(0.05*nchan); ch1 = (int)(0.95*nchan)-1;}
	      if (bh->f1 < bh->f0) {int t = nchan-1-ch1; ch1 = nchan-1-ch0; ch0 = t;} // high-to-low band
	      fc = lo + 0.5*(ch0+ch1+1)*dfch;
	      if (bh->f1 < bh->f0) fc = hi - 0.5*(ch0+ch1+1)*dfch;

	      lev[0] = (double *)malloc(sizeof(double)*ndump); lev[1] = (double *)malloc(sizeof(double)*ndump);
	      fstat  = (double *)malloc(sizeof(double)*ndump);
	      off_ew = (double *)malloc(sizeof(double)*ndump); off_ns = (double *)malloc(sizeof(double)*ndump);
	      xs = (double *)malloc(sizeof(double)*ndump); ys = (double *)malloc(sizeof(double)*ndump);
	      if (!dumpLevels(inFile,b,i,ch0,ch1,ndump,lev))
		{printf("WARNING: no data for %s %s\n",fname[j],bh->label); continue;}
	      sprintf(dsName,"%s/%s/metadata/obs_params",inFile->beamHeader[b].label,bh->label);
	      use = (allDumps==0) && readCompoundDouble(inFile->fileID,dsName,"FSTAT",fstat,ndump);

	      // Noise source: K per count = Tcal / <cal on - cal off> over the same frequencies.
	      // Tcal is the sum of the two receptors' tcal_noflag.dat values, as sdhdf_calibrate -tcal
	      // uses: each receptor's temperature is then on the total-intensity scale (an
	      // unpolarised source of antenna temperature T gives T in each receptor)
	      s->haveCal = 0;
	      if (inFile->beam[b].calBandHeader[i].nchan > 0 && inFile->beam[b].calBandHeader[i].ndump > 0 && nTcal > 0)
		{
		  int nc = inFile->beam[b].calBandHeader[i].nchan, ndc = inFile->beam[b].calBandHeader[i].ndump, m=0;
		  double *dc = (double *)malloc(sizeof(double)*nc),*tc = (double *)malloc(sizeof(double)*nc);
		  sdhdf_loadBandData(inFile,b,i,2);
		  sdhdf_loadBandData(inFile,b,i,3);
		  for (p=0;p<2;p++)
		    {
		      float *on  = (p==0) ? inFile->beam[b].bandData[i].cal_on_data.pol1 : inFile->beam[b].bandData[i].cal_on_data.pol2;
		      float *off = (p==0) ? inFile->beam[b].bandData[i].cal_off_data.pol1 : inFile->beam[b].bandData[i].cal_off_data.pol2;
		      m=0;
		      for (k=0;k<nc;k++)
			{
			  double f = inFile->beam[b].bandData[i].cal_on_data.freq[k],sd=0,t;
			  int it;
			  if (f < fc - 0.5*(ch1-ch0+1)*dfch || f > fc + 0.5*(ch1-ch0+1)*dfch) continue;
			  for (d=0;d<ndc;d++) sd += on[k+d*nc]-off[k+d*nc];
			  it = (int)floor((f-tcal[0].freq)/(tcal[1].freq-tcal[0].freq)+0.5);
			  if (it < 0 || it >= nTcal) continue;
			  t = tcal[it].scalAA + tcal[it].scalBB;
			  if (sd > 0 && t > 0) {dc[m] = sd/ndc; tc[m] = t; m++;}
			}
		      if (m > 0) {double dm = medianD(dc,m), tm = medianD(tc,m); kPerCount[p] = tm/dm; s->haveCal=1;}
		    }
		  free(dc); free(tc);
		  if (s->haveCal==0) kPerCount[0]=kPerCount[1]=1;
		}

	      // Offsets from the source (arcmin), along RA (x cos dec) and Dec
	      for (d=0;d<ndump;d++)
		{
		  sdhdf_obsParamsStruct *op = &(inFile->beam[b].bandData[i].astro_obsHeader[d]);
		  double dra = op->raDeg - ra0;
		  if (dra > 180) dra -= 360; else if (dra < -180) dra += 360;
		  off_ew[d] = dra*cos(dec0*M_PI/180.0)*60.0;
		  off_ns[d] = (op->decDeg - dec0)*60.0;
		  if (use && !(fstat[d]==2 || fstat[d]==3)) continue;
		  if (off_ew[d] < minA) minA = off_ew[d]; if (off_ew[d] > maxA) maxA = off_ew[d];
		  if (off_ns[d] < minB) minB = off_ns[d]; if (off_ns[d] > maxB) maxB = off_ns[d];
		}
	      rangeEW = maxA-minA; rangeNS = maxB-minB;
	      s->ns = (rangeNS > rangeEW);
	      for (d=0;d<ndump;d++)
		{
		  if (use && !(fstat[d]==2 || fstat[d]==3)) continue;
		  xs[n] = (s->ns) ? off_ns[d] : off_ew[d];
		  crossSum += (s->ns) ? off_ew[d] : off_ns[d];
		  elSum += inFile->beam[b].bandData[i].astro_obsHeader[d].el;
		  n++;
		}
	      strcpy(s->fname,fname[j]);
	      strcpy(s->source,inFile->beamHeader[b].source);
	      strcpy(s->band,bh->label);
	      s->freq = fc; s->npts = n;
	      s->cross = (n > 0) ? crossSum/n : 0; s->el = (n > 0) ? elSum/n : 0;
	      for (p=0;p<2;p++)
		{
		  double lambda = SPEED_LIGHT/(fc*1e6),fwhm0 = 1.2*lambda/diameter*180.0/M_PI*60.0;
		  int m=0;
		  for (d=0;d<ndump;d++)
		    {
		      if (use && !(fstat[d]==2 || fstat[d]==3)) continue;
		      ys[m++] = lev[p][d]*kPerCount[p];
		    }
		  s->ok[p] = (n > 10) && fitScan(xs,ys,n,fwhm0,s->par[p],s->err[p],&s->rms[p]);
		  out2(stdout,fout,"%s %s %.3f %s %s %.3f %.3f %.3f %.3f %.4g %.2g %.5g %.3g %.3g %s %d %.2f %.1f%s\n",
		       fname[j],bh->label,fc,(s->ns) ? "NS" : "EW",(p==0) ? "AA" : "BB",
		       s->par[p][2],s->err[p][2],s->par[p][1],s->err[p][1],s->par[p][0],s->err[p][0],
		       s->par[p][3],s->par[p][4],s->rms[p],(s->haveCal) ? "K" : "counts",n,s->cross,s->el,
		       (s->ok[p]) ? "" : "  # FIT FAILED");
		}
	      nScan++;
	      free(lev[0]); free(lev[1]); free(fstat); free(off_ew); free(off_ns); free(xs); free(ys);
	    }
	}
      sdhdf_closeFile(inFile);
    }

  // Combine EW and NS scans of the same band
  out2(stdout,fout,"\n# Summary: EW + NS pairs of the same band (Gaussian beam, Omega_MB = 1.133 FWHM_RA FWHM_Dec)\n");
  out2(stdout,fout,"# dRA, dDec: position of the beam peak in the recorded (encoder) coordinates relative to the\n");
  out2(stdout,fout,"#   catalogue position (the pointing correction is minus this). T in K on the total-intensity scale\n");
  out2(stdout,fout,"# freq(MHz) pol FWHM_RA(') FWHM_Dec(') FWHM/(lambda/D) dRA(\") dDec(\") T_peak(K) Tsys(K) S(Jy) Gain(K/Jy) eta_A eta_MB SEFD(Jy) EW_file NS_file\n");
  for (i=0;i<nScan;i++)
    {
      if (scan[i].ns) continue;
      for (j=0;j<nScan;j++)
	{
	  double lambda,S,omega;
	  if (!scan[j].ns || fabs(scan[j].freq-scan[i].freq) > 1.0) continue;
	  lambda = SPEED_LIGHT/(scan[i].freq*1e6);
	  S = (fluxSet > 0) ? fluxSet : sdhdf_calibratorFluxDensity(scan[i].source,scan[i].freq);
	  for (p=0;p<2;p++)
	    {
	      double *ew = scan[i].par[p],*ns = scan[j].par[p],tEW,tNS,tPeak,tsys,gain,etaA,etaMB,area;
	      if (!scan[i].ok[p] || !scan[j].ok[p]) continue;
	      // Peak corrected for how far each scan passed from the fitted beam centre
	      tEW = ew[0]*exp(4*M_LN2*pow((scan[i].cross - ns[1])/ns[2],2));
	      tNS = ns[0]*exp(4*M_LN2*pow((scan[j].cross - ew[1])/ew[2],2));
	      tPeak = 0.5*(tEW+tNS);
	      tsys  = 0.5*(ew[3]+ns[3]);
	      omega = 1.133*(ew[2]/60.0*M_PI/180.0)*(ns[2]/60.0*M_PI/180.0);
	      out2(stdout,fout,"%.3f %s %.3f %.3f %.3f %.1f %.1f %.4g %.4g",scan[i].freq,(p==0) ? "AA" : "BB",ew[2],ns[2],
		   0.5*(ew[2]+ns[2])/(lambda/diameter*180.0/M_PI*60.0),ew[1]*60.0,ns[1]*60.0,tPeak,tsys);
	      if (S > 0 && scan[i].haveCal && scan[j].haveCal)
		{
		  // Temperatures are on the total-intensity scale (see the noise source above)
		  area  = M_PI*diameter*diameter/4.0;
		  gain  = tPeak/S;
		  etaA  = 2*BOLTZMANN*gain/(1e-26*area);
		  etaMB = etaA*area*omega/(lambda*lambda);
		  out2(stdout,fout," %.4g %.4f %.4f %.4f %.2f",S,gain,etaA,etaMB,tsys/gain);
		}
	      else
		out2(stdout,fout," - - - - -");
	      out2(stdout,fout," %s %s\n",scan[i].fname,scan[j].fname);
	    }
	}
    }
  if (fout) fclose(fout);
  free(scan); free(tcal); free(inFile);
}
