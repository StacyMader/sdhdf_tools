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
// Software to sum spectra together.
//
// Usage:
// sdhdf_sum -o <outfilename> ... list of input filenames ...
//
// Every spectral dump of every input file is one input spectrum. Bands are matched to
// the first file's bands by frequency (sdhdf_findMatchingBand), and channels by index.
// Flagged channels are left out channel by channel. Optionally each spectrum is given
// an inverse-variance weight (-weight rms) and outliers are clipped channel by channel
// (-clip).
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "inspecta.h"
#include "hdf5.h"

#define VNUM "v2.0"
#define MAX_RMS_RANGES 64

void help()
{
  printf("sdhdf_sum:        %s\n",VNUM);
  printf("sdhfProc version: %s\n",SOFTWARE_VER);
  printf("author:           George Hobbs\n");
  printf("\n");
  printf("Software to sum spectra together\n");
  printf("\n\nCommand line arguments:\n\n");
  printf("-divN             Divide by the number of summed observations (i.e. form the mean)\n");
  printf("-weight <type>    none (default) or rms: weight each spectrum and polarisation by 1/rms^2\n");
  printf("                  (implies a weighted mean). The rms is 1.4826*MAD of the residuals from a\n");
  printf("                  straight line fitted within each -rmsRange (or the whole band), so it\n");
  printf("                  ignores the continuum offset/slope, lines and spikes but counts ripple\n");
  printf("-rmsRange <f0> <f1> Only use channels between f0 and f1 MHz for the rms (can be repeated).\n");
  printf("                  Choose line-free ranges; over a whole band a curved baseline inflates the rms\n");
  printf("-clip <n>         Per channel, leave out values more than n*1.4826*MAD from the median\n");
  printf("                  across the input spectra (implies a mean; needs >= 3 spectra). Remove\n");
  printf("                  baselines first (sdhdf_fitBaseline): spectra with different continuum\n");
  printf("                  offsets are otherwise clipped wholesale. With few spectra the median/MAD\n");
  printf("                  are noisy: -clip 3 leaves out ~4%% of pure-noise values for 6 spectra,\n");
  printf("                  ~0.5%% for 67\n");
  printf("-o <file>         Output filename\n");
  printf("-h                This help\n");
  printf("\n");
  printf("Every spectral dump in every file is summed. Bands are matched to the first file's bands\n");
  printf("by frequency and channels by index, so the band sets and names can differ between files.\n");
  printf("Flagged channels are left out; a channel with no contributions is flagged in the output.\n");
  printf("The output weights are the summed input weights (or, with -weight rms, the summed 1/rms^2).\n");

  printf("---------------------\n");
}

double spectrumRMS(float *v,unsigned char *flag,double *freq,int nchan,double rmsF0[],double rmsF1[],int nRms);
double medianOf(float *v,int n);

int main(int argc,char *argv[])
{
  int i,j,k,p,b,d;
  sdhdf_fileStruct *inFile;
  sdhdf_fileStruct *file0;
  sdhdf_fileStruct *outFile;
  float *out_data;
  float *out_wt;
  unsigned char *out_flag;
  double *num,*den,*wtSum;
  double tav=0;
  sdhdf_bandHeaderStruct *inBandParams;
  sdhdf_obsParamsStruct obsParams;
  long nchan,npol,ndump;
  int divN=0;
  int weightRMS=0;
  double clip=-1;
  double rmsF0[MAX_RMS_RANGES],rmsF1[MAX_RMS_RANGES];
  int nRms=0;
  int haveObsParams;

  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes=0;
  int nFreqAttributes=0;


  char outFileName[MAX_STRLEN];
  int nFiles=0;
  char **fname;

  // Kept only when clipping: every input spectrum for the current band
  float *store=NULL;
  unsigned char *storeFlag=NULL;
  float *storeWt=NULL;
  int nStore,maxStore=0;

  printf("Starting sdhdf_sum\n");

  if (!(inFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >onFile<\n");
      exit(1);
    }
  if (!(file0 = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >file0<\n");
      exit(1);
    }
  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >outFile<\n");
      exit(1);
    }

  sdhdf_initialiseFile(inFile);
  sdhdf_initialiseFile(file0);
  sdhdf_initialiseFile(outFile);

  fname = (char **)malloc(sizeof(char *)*argc);
  for (i=1;i<argc;i++)
    {
      if (strcmp(argv[i],"-o")==0)
	strcpy(outFileName,argv[++i]);
      else if (strcmp(argv[i],"-divN")==0)
	divN=1;
      else if (strcmp(argv[i],"-weight")==0)
	{
	  i++;
	  if (strcasecmp(argv[i],"rms")==0)
	    weightRMS=1;
	  else if (strcasecmp(argv[i],"none")!=0)
	    {printf("ERROR: unknown -weight type >%s< (use none or rms)\n",argv[i]); exit(1);}
	}
      else if (strcmp(argv[i],"-rmsRange")==0)
	{
	  if (nRms == MAX_RMS_RANGES)
	    {printf("ERROR: more than %d -rmsRange options\n",MAX_RMS_RANGES); exit(1);}
	  sscanf(argv[++i],"%lf",&rmsF0[nRms]);
	  sscanf(argv[++i],"%lf",&rmsF1[nRms++]);
	}
      else if (strcmp(argv[i],"-clip")==0)
	sscanf(argv[++i],"%lf",&clip);
      else if (strcmp(argv[i],"-h")==0) // Should actually free memory
	{help(); exit(1);}
      else
	{
	  fname[nFiles] = (char *)malloc(sizeof(char)*MAX_STRLEN);
	  strcpy(fname[nFiles++],argv[i]);
	}
    }
  printf("Have %d input files\n",nFiles);
  if (nFiles==0)
    {help(); exit(1);}
  if (nRms > 0 && weightRMS==0)
    printf("WARNING: -rmsRange has no effect without -weight rms\n");
  // A weighted or clipped result is only meaningful as a mean
  if (weightRMS==1 || clip > 0)
    divN=1;

  // Get information from the first file
  sdhdf_openFile(fname[0],file0,1);
  sdhdf_loadMetaData(file0);
  printf("Number of beams = %d\n",file0->nBeam);
  // Open the output file
  sdhdf_openFile(outFileName,outFile,3);
  printf("File opened for output >%s<\n",outFileName);

  for (b=0;b<file0->nBeam;b++)
    {
      inBandParams = (sdhdf_bandHeaderStruct *)malloc(sizeof(sdhdf_bandHeaderStruct)*file0->beam[b].nBand);
      sdhdf_copyBandHeaderStruct(file0->beam[b].bandHeader,inBandParams,file0->beam[b].nBand);

      for (i=0;i<file0->beam[b].nBand;i++)
	{
	  tav=0;
	  haveObsParams=0;
	  nStore=0;
	  sdhdf_loadBandData(file0,b,i,1);

	  printf("Processing band: %s\n",file0->beam[b].bandHeader[i].label);
	  nchan = file0->beam[b].bandHeader[i].nchan;
	  npol  = file0->beam[b].bandHeader[i].npol;
	  sdhdf_copyAttributes(file0->beam[b].bandData[i].astro_obsHeaderAttr,file0->beam[b].bandData[i].nAstro_obsHeaderAttributes,dataAttributes,&nDataAttributes);
	  sdhdf_copyAttributes(file0->beam[b].bandData[i].astro_obsHeaderAttr_freq,file0->beam[b].bandData[i].nAstro_obsHeaderAttributes_freq,freqAttributes,&nFreqAttributes);

	  num   = (double *)calloc(nchan*npol,sizeof(double));
	  den   = (double *)calloc(nchan*npol,sizeof(double));
	  wtSum = (double *)calloc(nchan,sizeof(double));

	  // OPEN AND CLOSE ALL THE FILES LOTS OF TIMES -- CAN IMPROVE THE CODING HERE
	  for (j=0;j<nFiles;j++)
	    {
	      int jb;
	      sdhdf_spectralDumpsStruct *in;
	      float *inP[4];

	      printf(" ... %s\n",fname[j]);
	      sdhdf_initialiseFile(inFile);
	      sdhdf_openFile(fname[j],inFile,1);
	      sdhdf_loadMetaData(inFile);

	      jb = sdhdf_findMatchingBand(file0,b,i,inFile);
	      if (jb < 0)
		{
		  printf("WARNING: %s has no band matching %s - skipping this file for this band\n",fname[j],file0->beam[b].bandHeader[i].label);
		  sdhdf_closeFile(inFile);
		  continue;
		}
	      if (inFile->beam[b].bandHeader[jb].npol != npol)
		{
		  printf("WARNING: %s band %s has %d polarisations, not %d - skipping this file for this band\n",fname[j],
			 inFile->beam[b].bandHeader[jb].label,inFile->beam[b].bandHeader[jb].npol,(int)npol);
		  sdhdf_closeFile(inFile);
		  continue;
		}
	      ndump = inFile->beam[b].bandHeader[jb].ndump;
	      sdhdf_loadBandData(inFile,b,jb,1);
	      {
		char unit0[MAX_STRLEN],unitIn[MAX_STRLEN];
		if (sdhdf_getAttributeString(dataAttributes,nDataAttributes,"UNIT",unit0) &&
		    sdhdf_getAttributeString(inFile->beam[b].bandData[jb].astro_obsHeaderAttr,inFile->beam[b].bandData[jb].nAstro_obsHeaderAttributes,"UNIT",unitIn) &&
		    strcmp(unit0,unitIn)!=0)
		  {
		    printf("ERROR: %s band %s is in units of >%s<, but %s is in >%s<. Cannot sum different units\n",fname[j],
			   inFile->beam[b].bandHeader[jb].label,unitIn,fname[0],unit0);
		    exit(1);
		  }
	      }
	      in = &(inFile->beam[b].bandData[jb].astro_data);
	      inP[0] = in->pol1; inP[1] = in->pol2; inP[2] = in->pol3; inP[3] = in->pol4;

	      if (clip > 0 && nStore+ndump > maxStore)
		{
		  maxStore = nStore+ndump;
		  store     = (float *)realloc(store,sizeof(float)*maxStore*npol*nchan);
		  storeFlag = (unsigned char *)realloc(storeFlag,sizeof(unsigned char)*maxStore*nchan);
		  storeWt   = (float *)realloc(storeWt,sizeof(float)*maxStore*npol);
		  if (!store || !storeFlag || !storeWt)
		    {printf("ERROR: unable to allocate memory to store %d spectra for -clip\n",maxStore); exit(1);}
		}

	      for (d=0;d<ndump;d++)
		{
		  float w[4];
		  unsigned char *flag = in->flag + (long)d*nchan;
		  float wtMean=0;
		  int skip=0;

		  for (p=0;p<npol;p++)
		    {
		      w[p] = 1;
		      if (weightRMS==1)
			{
			  // Cross terms take the mean variance of the two auto-correlations
			  double rms;
			  if (p < 2)
			    rms = spectrumRMS(inP[p]+(long)d*nchan,flag,in->freq+(long)d*nchan,nchan,rmsF0,rmsF1,nRms);
			  else
			    rms = sqrt(0.5*(1.0/w[0] + 1.0/w[1]));
			  if (!(rms > 0) || !isfinite(rms))
			    {
			      printf("WARNING: %s dump %d pol %d has no usable rms - spectrum left out\n",fname[j],d,p);
			      skip=1;
			      break;
			    }
			  w[p] = 1.0/(rms*rms);
			}
		      if (p < 2) wtMean += w[p]/(npol < 2 ? 1 : 2);
		    }
		  if (skip==1)
		    continue;

		  if (haveObsParams==0)
		    {
		      sdhdf_copySingleObsParams(inFile,b,jb,d,&obsParams);
		      haveObsParams=1;
		    }
		  tav += inFile->beam[b].bandHeader[jb].dtime;
		  for (k=0;k<nchan;k++)
		    {
		      if (flag[k]) continue;
		      wtSum[k] += (weightRMS==1) ? wtMean : in->dataWeights[(long)d*nchan+k];
		    }

		  if (clip > 0)
		    {
		      for (p=0;p<npol;p++)
			{
			  memcpy(store+((long)nStore*npol+p)*nchan,inP[p]+(long)d*nchan,sizeof(float)*nchan);
			  storeWt[nStore*npol+p] = w[p];
			}
		      memcpy(storeFlag+(long)nStore*nchan,flag,sizeof(unsigned char)*nchan);
		      nStore++;
		    }
		  else
		    {
		      for (p=0;p<npol;p++)
			{
			  for (k=0;k<nchan;k++)
			    {
			      if (flag[k]) continue;
			      num[(long)p*nchan+k] += w[p]*inP[p][(long)d*nchan+k];
			      den[(long)p*nchan+k] += w[p];
			    }
			}
		    }
		}
	      sdhdf_releaseBandData(inFile,b,jb,1);
	      sdhdf_closeFile(inFile);
	    }

	  if (clip > 0)
	    {
	      float *vals = (float *)malloc(sizeof(float)*(nStore > 0 ? nStore : 1));
	      float *dev  = (float *)malloc(sizeof(float)*(nStore > 0 ? nStore : 1));
	      int nUsed=0,nClipped=0;
	      if (nStore < 3)
		printf("WARNING: only %d spectra in band %s - not clipping\n",nStore,file0->beam[b].bandHeader[i].label);
	      for (p=0;p<npol;p++)
		{
		  for (k=0;k<nchan;k++)
		    {
		      int n=0,s;
		      double med=0,mad=0;
		      for (s=0;s<nStore;s++)
			if (!storeFlag[(long)s*nchan+k])
			  vals[n++] = store[((long)s*npol+p)*nchan+k];
		      if (n >= 3)
			{
			  med = medianOf(vals,n);
			  for (s=0;s<n;s++) dev[s] = fabs(vals[s]-med);
			  mad = 1.4826*medianOf(dev,n);
			}
		      for (s=0;s<nStore;s++)
			{
			  float v;
			  if (storeFlag[(long)s*nchan+k]) continue;
			  v = store[((long)s*npol+p)*nchan+k];
			  if (n >= 3 && mad > 0 && fabs(v-med) > clip*mad)
			    {nClipped++; continue;}
			  num[(long)p*nchan+k] += storeWt[s*npol+p]*v;
			  den[(long)p*nchan+k] += storeWt[s*npol+p];
			  nUsed++;
			}
		    }
		}
	      printf("Clipping: %d of %d values left out (%.2f%%)\n",nClipped,nUsed+nClipped,100.0*nClipped/(nUsed+nClipped > 0 ? nUsed+nClipped : 1));
	      free(vals);
	      free(dev);
	    }

	  out_data = (float *)calloc(nchan*npol,sizeof(float));
	  out_flag = (unsigned char *)calloc(nchan,sizeof(unsigned char));
	  out_wt   = (float *)calloc(nchan,sizeof(float));
	  for (k=0;k<nchan;k++)
	    {
	      int none=1;
	      for (p=0;p<npol;p++)
		{
		  long ip = (long)p*nchan+k;
		  if (den[ip] > 0)
		    {
		      none=0;
		      out_data[ip] = (divN==1) ? num[ip]/den[ip] : num[ip];
		    }
		}
	      out_flag[k] = none;
	      out_wt[k]   = wtSum[k];
	    }

	  printf("Writing the output\n");
	  inBandParams[i].ndump=1;
	  inBandParams[i].dtime = tav;
	  obsParams.dtime = tav;
	  ndump = 1;

	  sdhdf_writeSpectrumData(outFile,file0->beamHeader[b].label,file0->beam[b].bandHeader[i].label,b,i,out_data,file0->beam[b].bandData[i].astro_data.freq,1,nchan,1,npol,ndump,0,dataAttributes,nDataAttributes,freqAttributes,nFreqAttributes);
	  // Written here so that sdhdf_copyRemainder() does not copy the first file's (per-dump) versions
	  sdhdf_writeFlags(outFile,b,i,out_flag,nchan,ndump,file0->beamHeader[b].label,file0->beam[b].bandHeader[i].label);
	  sdhdf_writeDataWeights(outFile,b,i,out_wt,nchan,ndump,file0->beamHeader[b].label,file0->beam[b].bandHeader[i].label);
	  if (haveObsParams==1)
	    sdhdf_writeObsParams(outFile,file0->beam[b].bandHeader[i].label,file0->beamHeader[b].label,i,&obsParams,ndump,1,file0->primary[0].hdr_defn_version);
	  else
	    printf("WARNING: no input spectra for band %s\n",file0->beam[b].bandHeader[i].label);

	  sdhdf_releaseBandData(file0,b,i,1);
	  free(out_data);
	  free(out_flag);
	  free(out_wt);
	  free(num);
	  free(den);
	  free(wtSum);
	}
      sdhdf_writeBandHeader(outFile,inBandParams,file0->beamHeader[b].label,file0->beam[b].nBand,1,file0->primary[0].hdr_defn_version);
      free(inBandParams);
    }
  // Options only (not the input files), so that they are never truncated: sdhdf_calibrate
  // reads them to tell whether the result is a sum or a mean
  {
    char opts[MAX_STRLEN];
    snprintf(opts,sizeof(opts),"%s%s",divN ? "-divN " : "",weightRMS ? "-weight rms " : "");
    if (clip > 0)
      snprintf(opts+strlen(opts),sizeof(opts)-strlen(opts),"-clip %g ",clip);
    snprintf(opts+strlen(opts),sizeof(opts)-strlen(opts),"-o %s (%d input files)",outFileName,nFiles);
    sdhdf_addHistory(file0->history,file0->nHistory,"sdhdf_sum","INSPECTA software to sum spectra",opts);
    file0->nHistory++;
  }
  sdhdf_writeHistory(outFile,file0->history,file0->nHistory);
  sdhdf_copyRemainder(file0,outFile,0);

  sdhdf_closeFile(outFile);
  sdhdf_closeFile(file0);

  free(inFile);
  free(outFile);
  free(file0);
  free(store);
  free(storeFlag);
  free(storeWt);

  for (i=0;i<nFiles;i++)
    free(fname[i]);
  free(fname);

  printf("Complete: have written file %s\n",outFileName);
}

// Robust rms of one spectrum: 1.4826*MAD of the residuals from a straight line fitted
// (least squares) separately within each -rmsRange range, or across the whole band if
// none. The line takes out the continuum offset and slope; the MAD ignores lines and RFI
// spikes but, unlike channel-to-channel differences, includes ripple and other
// structure that adds to the noise of the sum. Returns -1 if fewer than 10 channels.
double spectrumRMS(float *v,unsigned char *flag,double *freq,int nchan,double rmsF0[],double rmsF1[],int nRms)
{
  int k,r,n=0;
  int nr = (nRms > 0) ? nRms : 1;
  float *resid = (float *)malloc(sizeof(float)*nchan);
  double rms=-1;

  for (r=0;r<nr;r++)
    {
      double sx=0,sy=0,sxx=0,sxy=0,m,c,x0=0,det;
      int nIn=0,first=-1;
      for (k=0;k<nchan;k++)
	{
	  double x;
	  if (flag[k] || !isfinite(v[k])) continue;
	  if (nRms > 0 && (freq[k] < rmsF0[r] || freq[k] > rmsF1[r])) continue;
	  if (first < 0) {first=k; x0=freq[k];}
	  x = freq[k]-x0; // offset for numerical conditioning
	  sx += x; sy += v[k]; sxx += x*x; sxy += x*v[k]; nIn++;
	}
      if (nIn < 3) continue;
      det = nIn*sxx - sx*sx;
      m = (det != 0) ? (nIn*sxy - sx*sy)/det : 0;
      c = (sy - m*sx)/nIn;
      for (k=first;k<nchan;k++)
	{
	  if (flag[k] || !isfinite(v[k])) continue;
	  if (nRms > 0 && (freq[k] < rmsF0[r] || freq[k] > rmsF1[r])) continue;
	  resid[n++] = v[k] - (m*(freq[k]-x0) + c);
	}
    }
  if (n >= 10)
    {
      double med = medianOf(resid,n);
      for (k=0;k<n;k++) resid[k] = fabs(resid[k]-med);
      rms = 1.4826*medianOf(resid,n);
    }
  free(resid);
  return rms;
}

int compareFloat(const void *a,const void *b)
{
  float x = *(const float *)a, y = *(const float *)b;
  return (x > y) - (x < y);
}

// Median of v[0..n-1] (reorders v)
double medianOf(float *v,int n)
{
  qsort(v,n,sizeof(float),compareFloat);
  return (n%2==1) ? v[n/2] : 0.5*(v[n/2-1]+v[n/2]);
}
