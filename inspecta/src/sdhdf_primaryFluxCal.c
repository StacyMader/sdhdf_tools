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
// Flux calibration from an ON and an OFF pointing on a continuum source, using the
// switched noise source spectra (calibrator_data) in both files:
//
//   Dcal = <cal on - cal off> on the OFF pointing   (noise source deflection)
//   Dsrc = <cal off>(ON) - <cal off>(OFF)           (source deflection)
//
//   S_cal = (S_src/2) * Dcal/Dsrc     (noise source flux density, per polarisation)
//   S_sys = (S_src/2) * <cal off>(OFF)/Dsrc  (system equivalent flux density)
//
// (an unpolarised source puts half its flux density into each receptor: the PSRCHIVE
// convention, used by the published Parkes .fluxcal files and sdhdf_calibrate)
//
// Mode 1 (default): S_src from a flux model -> writes a .fluxcal file (FLUX_CAL table)
//                   that sdhdf_calibrate -fluxcal can use.
// Mode 2 (-scal):   S_cal from an existing .fluxcal -> writes the source's measured
//                   flux density spectrum (text), e.g. for a variable source, or to
//                   extend a model beyond its range. That spectrum can then be the
//                   -model for mode 1.
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "inspecta.h"
#include "hdf5.h"
#include "fitsio.h"

#define VNUM "v1.0"
#define MAX_MODEL 65536
#define MAX_POL_CAL_CHAN 4096    // as in sdhdf_calibrate.c
#define MAX_COEFF 16

void help()
{
  printf("\nsdhdf_primaryFluxCal: %s\n",VNUM);
  printf("INSPECTA version:     %s\n",SOFTWARE_VER);
  printf("Author:               George Hobbs\n");
  printf("Flux calibration from ON and OFF pointings on a continuum source, using the switched noise source\n");
  printf("\nCommand line arguments:\n\n");
  printf("-h                This help\n");
  printf("-on <file>        ON-source pointing\n");
  printf("-off <file>       OFF-source pointing (same session)\n");
  printf("-o <file>         Output file: a .fluxcal file (mode 1) or a text spectrum (-scal)\n");
  printf("-src <name>       Source flux model to use (default: from the ON file's source name):\n");
  printf("                  1934-638 (Reynolds 1994, valid 408-8640 MHz)\n");
  printf("                  0407-658 (Hugo et al. 2018, valid 850-1720 MHz; channels outside are given zero weight)\n");
  printf("-model <file>     Flux model as a text file of 'frequency (MHz)  flux density (Jy)', e.g. from -scal.\n");
  printf("                  Linearly interpolated; zero weight outside its range or where the flux is <= 0\n");
  printf("-coeff c0 c1 ...  Flux model log10(S/Jy) = c0 + c1 L + c2 L^2 + ..., L = log10(f/GHz), e.g. a fit from\n");
  printf("                  the ATCA calibrator database or PSRCHIVE fluxcal.cfg (up to %d coefficients).\n",MAX_COEFF);
  printf("                  No validity range is applied: use it only within the frequency range of the fit\n");
  printf("-scal <file>     Instead of a .fluxcal, measure the source: S_src = S_cal * Dsrc/Dcal, with S_cal from\n");
  printf("                  this .fluxcal file (a path, a file in the runtime calibration directory, or 'nearest'/\n");
  printf("                  'auto' as for sdhdf_calibrate). Writes 'frequency (MHz) S_I (Jy) error S_AA S_BB'\n");
  printf("\nThe .fluxcal file has one channel per noise source channel on a uniform grid covering the\n");
  printf("observed bands; unmeasured or invalid channels have zero weight (sdhdf_calibrate flags them).\n");
  printf("S_CAL/S_SYS are written in mJy, as in the Parkes published files.\n");
  printf("\nExamples:\n\n");
  printf("sdhdf_primaryFluxCal -on 1934_on.hdf -off 1934_off.hdf -o uwl_221012_045311.fluxcal\n");
  printf("sdhdf_primaryFluxCal -on 0407_on.hdf -off 0407_off.hdf -scal uwl_221012_045311.fluxcal -o 0407.flux\n");
  exit(1);
}

// log10(S/Jy) = a0 + a1 L + a2 L^2 + ..., L = log10(f/GHz) (as in PSRCHIVE fluxcal.cfg)
double polyModel(double fMHz,const double *a,int n)
{
  double L = log10(fMHz/1000.0),logS=0,Lp=1;
  int i;
  for (i=0;i<n;i++)
    {
      logS += a[i]*Lp;
      Lp *= L;
    }
  return pow(10.0,logS);
}

// Flux density (Jy) of the chosen model at fMHz, or -1 if outside its valid range
double sourceFlux(int model,double fMHz,double *modelF,double *modelS,int nModel,double *coeff,int nCoeff)
{
  const double a1934[4] = {1.1704,0.2486,-1.6497,0.605334};  // Reynolds 1994
  const double a0407[4] = {1.3499,-1.0387,-0.3467,0.0861};   // Hugo et al. 2018
  int i;

  if (model==1)
    return (fMHz >= 408 && fMHz <= 8640) ? polyModel(fMHz,a1934,4) : -1;
  if (model==2)
    return (fMHz >= 850 && fMHz <= 1720) ? polyModel(fMHz,a0407,4) : -1;
  if (model==4)
    return polyModel(fMHz,coeff,nCoeff);
  // Tabulated model (frequency ascending)
  if (fMHz < modelF[0] || fMHz > modelF[nModel-1])
    return -1;
  for (i=0;i<nModel-1;i++)
    if (fMHz <= modelF[i+1])
      return modelS[i] + (modelS[i+1]-modelS[i])*(fMHz-modelF[i])/(modelF[i+1]-modelF[i]);
  return modelS[nModel-1];
}

// Mean and standard error of the mean over the cal dumps of one cal spectrum channel
void meanErr(float *data,int nchan,int ndump,int k,double *mean,double *err)
{
  int j;
  double s=0,s2=0;
  for (j=0;j<ndump;j++)
    {
      s  += data[k+j*nchan];
      s2 += data[k+j*nchan]*data[k+j*nchan];
    }
  *mean = s/ndump;
  *err  = (ndump > 1) ? sqrt(fmax(s2/ndump - (*mean)*(*mean),0)/(ndump-1)) : 0;
}

int main(int argc,char *argv[])
{
  int i,j,k,b,p;
  char fnameOn[MAX_STRLEN]="",fnameOff[MAX_STRLEN]="",outName[MAX_STRLEN]="";
  char srcName[MAX_STRLEN]="",modelFile[MAX_STRLEN]="",scalFile[MAX_STRLEN]="";
  sdhdf_fileStruct *onFile,*offFile;
  int model=0; // 1 = 1934-638, 2 = 0407-658, 3 = tabulated, 4 = -coeff
  double *modelF=NULL,*modelS=NULL;
  int nModel=0;
  double coeff[MAX_COEFF];
  int nCoeff=0;
  sdhdf_fluxCalibration *scal=NULL;
  int nScal=0;

  // Results on the noise source channels of all bands
  int nOut=0,maxOut=0;
  double *oFreq=NULL;
  double *oVal[2]={NULL,NULL},*oErr[2]={NULL,NULL},*oSys[2]={NULL,NULL},*oSysErr[2]={NULL,NULL};
  int *oValid=NULL;
  double mjd;

  if (argc==1)
    help();
  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-on")==0)
	strcpy(fnameOn,argv[++i]);
      else if (strcmp(argv[i],"-off")==0)
	strcpy(fnameOff,argv[++i]);
      else if (strcmp(argv[i],"-o")==0)
	strcpy(outName,argv[++i]);
      else if (strcmp(argv[i],"-src")==0)
	strcpy(srcName,argv[++i]);
      else if (strcmp(argv[i],"-model")==0)
	strcpy(modelFile,argv[++i]);
      else if (strcmp(argv[i],"-coeff")==0)
	{
	  // Every following argument that is a number (coefficients can be negative)
	  char *end;
	  while (i+1 < argc)
	    {
	      double v = strtod(argv[i+1],&end);
	      if (end==argv[i+1] || *end!='\0') break;
	      if (nCoeff == MAX_COEFF)
		{printf("ERROR: more than %d -coeff values\n",MAX_COEFF); exit(1);}
	      coeff[nCoeff++] = v;
	      i++;
	    }
	  if (nCoeff==0)
	    {printf("ERROR: -coeff needs at least one coefficient\n"); exit(1);}
	}
      else if (strcmp(argv[i],"-scal")==0)
	strcpy(scalFile,argv[++i]);
      else if (strcmp(argv[i],"-h")==0)
	help();
      else
	{printf("ERROR: unknown argument >%s<\n",argv[i]); exit(1);}
    }
  if (strlen(fnameOn)==0 || strlen(fnameOff)==0 || strlen(outName)==0)
    {printf("ERROR: -on, -off and -o are all required\n"); exit(1);}

  if (!(onFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))) ||
      !(offFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for the input files\n");
      exit(1);
    }
  sdhdf_initialiseFile(onFile);
  sdhdf_initialiseFile(offFile);
  if (sdhdf_openFile(fnameOn,onFile,1)==-1 || sdhdf_openFile(fnameOff,offFile,1)==-1)
    {printf("ERROR: unable to open %s or %s\n",fnameOn,fnameOff); exit(1);}
  sdhdf_loadMetaData(onFile);
  sdhdf_loadMetaData(offFile);
  mjd = onFile->beam[0].bandData[0].astro_obsHeader[0].mjd + onFile->beam[0].bandData[0].astro_obsHeader[0].fractional_mjd;
  if (strlen(srcName)==0)
    strcpy(srcName,onFile->beamHeader[0].source);

  // The source flux model (not needed with -scal)
  if (strlen(scalFile) > 0)
    {
      char obsDir[1024];
      scal = (sdhdf_fluxCalibration *)malloc(sizeof(sdhdf_fluxCalibration)*MAX_POL_CAL_CHAN);
      sdhdf_getTelescopeDirName(onFile->primary[0].telescope,obsDir);
      sdhdf_loadFluxCal(scal,&nScal,obsDir,onFile->primary[0].rcvr,scalFile,(float)mjd);
    }
  else if (nCoeff > 0)
    {
      model=4;
      printf("Flux model: log10(S/Jy) =");
      for (i=0;i<nCoeff;i++) printf(" %+g L^%d",coeff[i],i);
      printf(", L = log10(f/GHz); S(1.4 GHz) = %.3f Jy, S(3 GHz) = %.3f Jy\n",polyModel(1400,coeff,nCoeff),polyModel(3000,coeff,nCoeff));
      printf("WARNING: no validity range is applied to -coeff: check the fit covers the observed bands\n");
    }
  else if (strlen(modelFile) > 0)
    {
      FILE *fin;
      char line[1024];
      model=3;
      modelF = (double *)malloc(sizeof(double)*MAX_MODEL);
      modelS = (double *)malloc(sizeof(double)*MAX_MODEL);
      if (!(fin = fopen(modelFile,"r")))
	{printf("ERROR: unable to open model file %s\n",modelFile); exit(1);}
      while (fgets(line,1024,fin)!=NULL && nModel < MAX_MODEL)
	if (line[0]!='#' && sscanf(line,"%lf %lf",&modelF[nModel],&modelS[nModel])==2 && modelS[nModel] > 0)
	  nModel++;
      fclose(fin);
      if (nModel < 2)
	{printf("ERROR: fewer than 2 usable lines in %s\n",modelFile); exit(1);}
      printf("Flux model: %d points from %s (%.1f-%.1f MHz)\n",nModel,modelFile,modelF[0],modelF[nModel-1]);
    }
  else if (strstr(srcName,"1934"))
    {model=1; printf("Flux model: 1934-638, Reynolds (1994), valid 408-8640 MHz\n");}
  else if (strstr(srcName,"0407") || strstr(srcName,"0408"))
    {model=2; printf("Flux model: 0407-658, Hugo et al. (2018), valid 850-1720 MHz only\n");}
  else
    {
      printf("ERROR: no flux model for source >%s<. Use -src 1934-638/0407-658, -model <file>, or -scal <file>\n",srcName);
      exit(1);
    }

  for (b=0;b<onFile->nBeam;b++)
    {
      for (i=0;i<onFile->beam[b].nBand;i++)
	{
	  int jOff = sdhdf_findMatchingBand(onFile,b,i,offFile);
	  int nchan,ndOn,ndOff;
	  sdhdf_spectralDumpsStruct *onC,*onF,*offC,*offF;

	  if (jOff < 0)
	    {
	      printf("WARNING: OFF file has no band matching %s - skipped\n",onFile->beam[b].bandHeader[i].label);
	      continue;
	    }
	  nchan = onFile->beam[b].calBandHeader[i].nchan;
	  ndOn  = onFile->beam[b].calBandHeader[i].ndump;
	  ndOff = offFile->beam[b].calBandHeader[jOff].ndump;
	  if (nchan <= 0 || ndOn <= 0 || ndOff <= 0 || offFile->beam[b].calBandHeader[jOff].nchan != nchan)
	    {
	      printf("WARNING: no usable noise source data for band %s - skipped\n",onFile->beam[b].bandHeader[i].label);
	      continue;
	    }
	  sdhdf_loadBandData(onFile,b,i,2);
	  sdhdf_loadBandData(onFile,b,i,3);
	  sdhdf_loadBandData(offFile,b,jOff,2);
	  sdhdf_loadBandData(offFile,b,jOff,3);
	  onC  = &(onFile->beam[b].bandData[i].cal_on_data);
	  onF  = &(onFile->beam[b].bandData[i].cal_off_data);
	  offC = &(offFile->beam[b].bandData[jOff].cal_on_data);
	  offF = &(offFile->beam[b].bandData[jOff].cal_off_data);

	  if (nOut+nchan > maxOut)
	    {
	      maxOut = nOut+nchan;
	      oFreq  = (double *)realloc(oFreq,sizeof(double)*maxOut);
	      oValid = (int *)realloc(oValid,sizeof(int)*maxOut);
	      for (p=0;p<2;p++)
		{
		  oVal[p]    = (double *)realloc(oVal[p],sizeof(double)*maxOut);
		  oErr[p]    = (double *)realloc(oErr[p],sizeof(double)*maxOut);
		  oSys[p]    = (double *)realloc(oSys[p],sizeof(double)*maxOut);
		  oSysErr[p] = (double *)realloc(oSysErr[p],sizeof(double)*maxOut);
		}
	    }
	  for (k=0;k<nchan;k++)
	    {
	      double f = onC->freq[k];
	      double sSrc=-1,sCal[2]={-1,-1};
	      int valid=1;

	      if (fabs(offC->freq[k]-f) > 1e-3)
		{
		  printf("ERROR: noise source frequencies differ between the ON and OFF files in band %s\n",onFile->beam[b].bandHeader[i].label);
		  exit(1);
		}
	      if (scal==NULL)
		{
		  sSrc = sourceFlux(model,f,modelF,modelS,nModel,coeff,nCoeff);
		  if (sSrc <= 0) valid=0;
		}
	      else
		{
		  // S_cal at this frequency: the .fluxcal channel it falls in (assumed equally spaced)
		  double df = scal[1].freq - scal[0].freq;
		  int iCal = (int)floor((f - scal[0].freq)/df + 0.5);
		  if (iCal < 0 || iCal >= nScal || scal[iCal].scalAA <= 0 || scal[iCal].scalBB <= 0)
		    valid=0;
		  else
		    {sCal[0] = scal[iCal].scalAA; sCal[1] = scal[iCal].scalBB;}
		}

	      oFreq[nOut] = f;
	      for (p=0;p<2;p++)
		{
		  float *pOnF  = (p==0) ? onF->pol1  : onF->pol2;
		  float *pOffC = (p==0) ? offC->pol1 : offC->pol2;
		  float *pOffF = (p==0) ? offF->pol1 : offF->pol2;
		  double onOff,eOnOff,offOn,eOffOn,offOff,eOffOff;
		  double dCal,eDcal,dSrc,eDsrc,rel;

		  meanErr(pOnF,nchan,ndOn,k,&onOff,&eOnOff);     // ON pointing, cal off
		  meanErr(pOffC,nchan,ndOff,k,&offOn,&eOffOn);   // OFF pointing, cal on
		  meanErr(pOffF,nchan,ndOff,k,&offOff,&eOffOff); // OFF pointing, cal off
		  dCal  = offOn - offOff;
		  eDcal = sqrt(eOffOn*eOffOn + eOffOff*eOffOff);
		  dSrc  = onOff - offOff;
		  eDsrc = sqrt(eOnOff*eOnOff + eOffOff*eOffOff);
		  if (!(dCal > 0) || !(dSrc > 0) || !isfinite(dCal) || !isfinite(dSrc))
		    {valid=0; oVal[p][nOut]=oErr[p][nOut]=oSys[p][nOut]=oSysErr[p][nOut]=0; continue;}
		  rel = sqrt(pow(eDcal/dCal,2) + pow(eDsrc/dSrc,2));
		  // An unpolarised source puts S_src/2 into each receptor (PSRCHIVE convention,
		  // as in the published Parkes .fluxcal files)
		  if (scal==NULL)
		    {
		      oVal[p][nOut]    = (valid) ? 0.5*sSrc*dCal/dSrc : 0;      // S_cal
		      oErr[p][nOut]    = oVal[p][nOut]*rel;
		      oSys[p][nOut]    = (valid) ? 0.5*sSrc*offOff/dSrc : 0;    // S_sys
		      oSysErr[p][nOut] = oSys[p][nOut]*sqrt(pow(eOffOff/offOff,2) + pow(eDsrc/dSrc,2));
		    }
		  else
		    {
		      oVal[p][nOut] = (valid) ? sCal[p]*dSrc/dCal : 0;          // S_src/2 in this receptor
		      oErr[p][nOut] = oVal[p][nOut]*rel;
		      oSys[p][nOut] = oSysErr[p][nOut] = 0;
		    }
		}
	      oValid[nOut] = valid;
	      nOut++;
	    }
	}
    }
  if (nOut < 2)
    {printf("ERROR: no noise source channels measured\n"); exit(1);}

  if (scal != NULL)
    {
      // Mode 2: the source's measured flux density spectrum
      FILE *fout;
      int nValid=0;
      if (!(fout = fopen(outName,"w")))
	{printf("ERROR: unable to open %s\n",outName); exit(1);}
      fprintf(fout,"# Flux density of %s measured with sdhdf_primaryFluxCal -scal %s\n",srcName,scalFile);
      fprintf(fout,"# ON %s  OFF %s  MJD %.5f\n",fnameOn,fnameOff,mjd);
      fprintf(fout,"# freq(MHz)  S_I(Jy)  err(Jy)  S_AA(Jy)  S_BB(Jy)   (S_I = S_AA + S_BB, each receptor receiving half)\n");
      for (k=0;k<nOut;k++)
	{
	  if (!oValid[k]) continue;
	  fprintf(fout,"%.4f %.5g %.3g %.5g %.5g\n",oFreq[k],oVal[0][k]+oVal[1][k],
		  sqrt(oErr[0][k]*oErr[0][k]+oErr[1][k]*oErr[1][k]),oVal[0][k],oVal[1][k]);
	  nValid++;
	}
      fclose(fout);
      printf("Wrote the flux density of %s at %d of %d noise source channels to %s\n",srcName,nValid,nOut,outName);
    }
  else
    {
      // Mode 1: a .fluxcal file, on a uniform grid of noise source channels
      fitsfile *fptr;
      int status=0,nGrid,nValid=0;
      double f0=oFreq[0],f1=oFreq[0],df=fabs(oFreq[1]-oFreq[0]);
      double *gFreq;
      float *gWts,*gScal,*gScalErr,*gSys,*gSysErr;
      char fitsName[MAX_STRLEN+1],dateObs[64],*ttype[6],*tform[6],*tunit[6],form[6][32];
      long imjd = (long)floor(mjd);
      long smjd = (long)floor((mjd-imjd)*86400.0);

      for (k=0;k<nOut;k++) {if (oFreq[k] < f0) f0=oFreq[k]; if (oFreq[k] > f1) f1=oFreq[k];}
      nGrid = (int)floor((f1-f0)/df + 0.5) + 1;
      gFreq    = (double *)malloc(sizeof(double)*nGrid);
      gWts     = (float *)calloc(nGrid,sizeof(float));
      gScal    = (float *)calloc(2*nGrid,sizeof(float));
      gScalErr = (float *)calloc(2*nGrid,sizeof(float));
      gSys     = (float *)calloc(2*nGrid,sizeof(float));
      gSysErr  = (float *)calloc(2*nGrid,sizeof(float));
      for (k=0;k<nGrid;k++)
	gFreq[k] = f0 + k*df;
      for (k=0;k<nOut;k++)
	{
	  int g = (int)floor((oFreq[k]-f0)/df + 0.5);
	  if (!oValid[k] || gWts[g] > 0) continue;
	  gWts[g] = 1;
	  for (p=0;p<2;p++)
	    {
	      // mJy, as in the published Parkes files (sdhdf_loadFluxCal divides by 1000)
	      gScal[p*nGrid+g]    = 1000.0*oVal[p][k];
	      gScalErr[p*nGrid+g] = 1000.0*oErr[p][k];
	      gSys[p*nGrid+g]     = 1000.0*oSys[p][k];
	      gSysErr[p*nGrid+g]  = 1000.0*oSysErr[p][k];
	    }
	  nValid++;
	}

      // DATE-OBS as yyyy-mm-ddThh:mm:ss from the UTC_START yyyy-mm-dd-hh:mm:ss
      snprintf(dateObs,sizeof(dateObs),"%s",onFile->primary[0].utc0);
      if (strlen(dateObs) > 10 && dateObs[10]=='-') dateObs[10]='T';

      snprintf(fitsName,sizeof(fitsName),"!%s",outName); // ! = overwrite
      fits_create_file(&fptr,fitsName,&status);
      fits_create_img(fptr,BYTE_IMG,0,NULL,&status);
      fits_update_key(fptr,TSTRING,"FITSTYPE","PSRFITS","FITS definition for pulsar data files",&status);
      fits_update_key(fptr,TSTRING,"TELESCOP",onFile->primary[0].telescope,"Telescope name",&status);
      fits_update_key(fptr,TSTRING,"FRONTEND",onFile->primary[0].rcvr,"Receiver ID",&status);
      fits_update_key(fptr,TSTRING,"SRC_NAME",srcName,"Source or scan ID",&status);
      fits_update_key(fptr,TSTRING,"DATE-OBS",dateObs,"Date of observation (UTC)",&status);
      fits_update_key(fptr,TLONG,"STT_IMJD",&imjd,"Start MJD (UTC days)",&status);
      fits_update_key(fptr,TLONG,"STT_SMJD",&smjd,"[s] Start time (sec past UTC 00h)",&status);
      fits_write_comment(fptr,"Written by INSPECTA sdhdf_primaryFluxCal from the switched noise source",&status);
      fits_write_comment(fptr,(model==1) ? "Flux model: 1934-638, Reynolds (1994)" :
			 (model==2) ? "Flux model: 0407-658, Hugo et al. (2018), 850-1720 MHz" :
			 (model==4) ? "Flux model: polynomial in log10(f/GHz) (-coeff)" : "Flux model: tabulated (-model)",&status);
      if (model==4)
	{
	  char coeffStr[1024]="Coefficients:";
	  for (i=0;i<nCoeff;i++)
	    snprintf(coeffStr+strlen(coeffStr),sizeof(coeffStr)-strlen(coeffStr)," %.6g",coeff[i]);
	  fits_write_comment(fptr,coeffStr,&status);
	}

      ttype[0]="DAT_FREQ"; ttype[1]="DAT_WTS"; ttype[2]="S_SYS"; ttype[3]="S_SYSERR"; ttype[4]="S_CAL"; ttype[5]="S_CALERR";
      sprintf(form[0],"%dD",nGrid); sprintf(form[1],"%dE",nGrid);
      for (p=2;p<6;p++) sprintf(form[p],"%dE",2*nGrid);
      for (p=0;p<6;p++) tform[p]=form[p];
      tunit[0]="MHz"; tunit[1]=""; tunit[2]=tunit[3]=tunit[4]=tunit[5]="mJy";
      fits_create_tbl(fptr,BINARY_TBL,1,6,ttype,tform,tunit,"FLUX_CAL",&status);
      fits_update_key(fptr,TINT,"NCHAN",&nGrid,"Number of frequency channels",&status);
      {int nrcvr=2; fits_update_key(fptr,TINT,"NRCVR",&nrcvr,"Number of receiver polarisation channels",&status);}
      fits_write_col(fptr,TDOUBLE,1,1,1,nGrid,gFreq,&status);
      fits_write_col(fptr,TFLOAT,2,1,1,nGrid,gWts,&status);
      fits_write_col(fptr,TFLOAT,3,1,1,2*nGrid,gSys,&status);
      fits_write_col(fptr,TFLOAT,4,1,1,2*nGrid,gSysErr,&status);
      fits_write_col(fptr,TFLOAT,5,1,1,2*nGrid,gScal,&status);
      fits_write_col(fptr,TFLOAT,6,1,1,2*nGrid,gScalErr,&status);
      fits_close_file(fptr,&status);
      fits_report_error(stderr,status);
      if (status)
	{printf("ERROR: failed to write %s\n",outName); exit(1);}
      printf("Wrote %s: %d channels (%.1f-%.1f MHz), %d valid\n",outName,nGrid,f0,f1,nValid);
      free(gFreq); free(gWts); free(gScal); free(gScalErr); free(gSys); free(gSysErr);
    }

  sdhdf_closeFile(onFile);
  sdhdf_closeFile(offFile);
  free(onFile);
  free(offFile);
  free(oFreq); free(oValid);
  for (p=0;p<2;p++) {free(oVal[p]); free(oErr[p]); free(oSys[p]); free(oSysErr[p]);}
  free(modelF); free(modelS); free(scal);
}
