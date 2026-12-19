// From file *** MUST IMPLEMENT
// Shouldn't copy weights/flags if not requested
// Band edge RFI
// Fix issue about loading all band data
//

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
// Software to flag data automatically
//
// Usage:
// sdhdf_autoFlag
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "inspecta.h"
#include "hdf5.h"
#include <cpgplot.h>
#include "TKfit.h"

#define VNUM "v2.0"
#define MAX_RFI 512

void flagDataPoint(sdhdf_fileStruct *inFile,int b,int i,int j,int s);
void flagPersistentRFI(sdhdf_fileStruct *inFile,sdhdf_rfi *rfi,int nRFI,int b,int i);
void flagTransientRFI(sdhdf_fileStruct *inFile,sdhdf_transient_rfi *transient_rfi,int nTransientRFI,int b,int i);
void flagAutoDump(sdhdf_fileStruct *inFile,float autoFlagDump_sigma,int b,int i,int inverse,int eachPol,int *spectraChanged);
static int cmpFloat(const void *a,const void *b) {float x=*(const float *)a,y=*(const float *)b; return (x>y)-(x<y);}
// Median of v[0..n-1], sorting it in place (callers pass scratch buffers).
static float medianInPlace(float *v,int n)
{
  qsort(v,n,sizeof(float),cmpFloat);
  return (n%2==1) ? v[n/2] : 0.5*(v[n/2-1]+v[n/2]);
}
#define MINCHAN_SHAPE 16   // unflagged channels needed to measure a dump's shape

// -calJump: broadband power jumps found from the noise-source OFF level (see calJumpLevels)
#define CALJUMP_MAXBAND 1024     // beams x bands per file
static float calJumpLevel(sdhdf_fileStruct *inFile,int b,int i,int k);
static void calJumpLevels(char fname[][MAX_STRLEN],int nFiles,float factor,float *fileMax,float *bandMedian);
void flagNarrowRFI(sdhdf_fileStruct *inFile,int b,int i);

// Channel flags of one band of a -from file: a channel counts as flagged if it is flagged
// in any spectral dump. The frequency axis is stored as first channel + spacing
typedef struct fromBandStruct {
  int beam;
  int nchan;
  double f0;
  double df;
  unsigned char *flag;
} fromBandStruct;

fromBandStruct *loadFromFlags(char *fname,int *nFromBand);
void flagFromFile(sdhdf_fileStruct *inFile,fromBandStruct *from,int nFromBand,int b,int i);

void help()
{
  printf("\nsdhdf_autoFlag:     %s\n",VNUM);
  printf("INSPECTA version:   %s\n",SOFTWARE_VER);
  printf("Author:             George Hobbs\n");
  printf("Software to conduct automatic RFI flagging of SDHDF files\n");

  printf("\nCommand line arguments:\n\n");
  printf("-h                  This help\n");
  printf("-e <extension>      Output file extension\n");
  printf("-persistent         Flag persistent RFI\n");
  printf("-transient          Flag transient RFI\n");
  printf("-autoFlagDump <s>   Flag whole spectral dumps whose spectral SHAPE (the dump\'s band divided\n");
  printf("                    by its own median level) departs from the band\'s median shape by more\n");
  printf("                    than s x the robust sdev (1.4826 x MAD) of that departure over the\n");
  printf("                    dumps, per band (e.g. RFI bursts; flag before sdhdf_modify -T).\n");
  printf("                    Dividing the level out is what keeps a bright source from tripping it:\n");
  printf("                    a source raises Tsys and so scales the whole band, RFI changes its shape\n");
  printf("-autoFlagDumpOnePol <p> Run the -autoFlagDump test on polarisation p (1 or 2) only, and zero\n");
  printf("                    that polarisation in an outlying dump instead of flagging the dump\n");
  printf("-autoFlagDumpInverse Keep only the few good dumps when most are bad (see below)\n");
  printf("-calJump <f>        Flag a band of a file whose noise-source OFF level (median over channels\n");
  printf("                    of (AA+BB)/2) exceeds f x the median over all calibration dumps of all\n");
  printf("                    the input files, in any calibration dump: a broadband power jump. Use it\n");
  printf("                    alongside -autoFlagDump, which by design does not see a jump that is\n");
  printf("                    smooth across the band (that is how it tells a source from RFI).\n");
  printf("                    Give all files of a session together (e.g. f = 3)\n");
  printf("-flag <f0> <f1>     Flag the channels between f0 and f1 MHz in every dump (repeatable)\n");
  printf("-unflag <f0> <f1>   Clear the flags between f0 and f1 MHz in every dump: those in the input\n");
  printf("                    file and those set by -persistent, -transient or -flag (repeatable;\n");
  printf("                    -narrow and -autoFlagDump are applied after it)\n");
  printf("-narrow             Flag single-channel spikes against the neighbouring channels\n");
  printf("-resetWeights       Set all channel weights to 1\n");
  printf("-from <filename>    Copy the flags from this file: a channel is flagged if the channel\n");
  printf("                    at the same frequency (same beam) is flagged in any of its spectral\n");
  printf("                    dumps. Matched by frequency, so the file can have different bands,\n");
  printf("                    dumps or channel widths (e.g. a flagged sdhdf_sum output)\n");

  printf("\n\n");
  printf("-autoFlagDumpInverse replaces the shape test with a mean-power test: every spectral dump is flagged\n");
  printf("apart from those whose mean power is below the mean over the dumps minus <s> x their standard\n");
  printf("deviation.  Use it to keep the few good dumps when most are bad (the shape test assumes most are good)\n");
  printf("\nExample:\n\n");
  printf("sdhdf_autoFlag -e flag -persistent file.hdf\n\n");

  exit(1);
}

int main(int argc,char *argv[])
{
  sdhdf_fileStruct *inFile,*fromFile;
  int i,j,ii,b,k,s;
  int nFiles=0;
  char fname[MAX_FILES][MAX_STRLEN];
  char extension[MAX_STRLEN]="autoFlag";

  int nTransientRFI=0;
  int nRFI=0;
  int setWt = 0;
  int nManualRFI = 0;
  
  char oname[MAX_STRLEN];
  sdhdf_fileStruct *outFile;
  int nband;
  
  int fromFlag = 0; // = 1 => copy flag table from another file
  int bandEdgeFlag = 0;
  int persistentFlag = 0;
  int transientFlag = 0;
  int narrowFlag = 0;

  int resetWeights=0;
  
  double freq;
  int flagIt;
  int haveFlag;
  int copyType;
  int autoFlagInverse=0;
  
  float bandEdge=0;
  sdhdf_rfi rfi[MAX_RFI];
  sdhdf_rfi manual_rfi[MAX_RFI];
  double unflag_f0[MAX_RFI],unflag_f1[MAX_RFI];
  int nUnflag=0;
  sdhdf_transient_rfi transient_rfi[MAX_RFI];
  char args[MAX_ARGLEN]="";
  int autoFlagDump=0;
  int autoFlagOnePol=-1;
  float autoFlagDump_sigma=3;
  float calJump=0;
  float *calJumpMax=NULL,*calJumpMedian=NULL;
  char fromFileName[MAX_STRLEN];
  fromBandStruct *fromBand=NULL;
  int nFromBand=0;
  int spectraChanged=0;
  
  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes=0;
  int nFreqAttributes=0;

  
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

  if (argc==1)
    help();

  sdhdf_storeArguments(args,MAX_ARGLEN,argc,argv);
  for (i=1;i<argc;i++)
    {      
      if (strcmp(argv[i],"-from")==0)	{strcpy(fromFileName,argv[++i]); fromFlag=1;}
      else if (strcmp(argv[i],"-e")==0) strcpy(extension,argv[++i]);
      else if (strcmp(argv[i],"-edge")==0) {sscanf(argv[++i],"%f",&bandEdge); bandEdgeFlag=1;}
      else if (strcmp(argv[i],"-persistent")==0) {persistentFlag=1;}
      else if (strcmp(argv[i],"-transient")==0) {transientFlag=1;}
      else if (strcasecmp(argv[i],"-resetWeights")==0) {resetWeights=1;}
      else if (strcmp(argv[i],"-narrow")==0) {narrowFlag=1;}
      else if (strcasecmp(argv[i],"-autoFlagDump")==0) {autoFlagDump=1; sscanf(argv[++i],"%f",&autoFlagDump_sigma);}
      else if (strcasecmp(argv[i],"-autoFlagDumpOnePol")==0)
	sscanf(argv[++i],"%d",&autoFlagOnePol);
      else if (strcasecmp(argv[i],"-autoFlagDumpInverse")==0)
	autoFlagInverse=1;
      else if (strcmp(argv[i],"-h")==0) help();
      else if (strcasecmp(argv[i],"-unflag")==0)
	{
	  sscanf(argv[++i],"%lf",&unflag_f0[nUnflag]);
	  sscanf(argv[++i],"%lf",&unflag_f1[nUnflag]);
	  nUnflag++;
	}
      else if (strcasecmp(argv[i],"-calJump")==0)
	sscanf(argv[++i],"%f",&calJump);
      else if (strcasecmp(argv[i],"-flag")==0)
	{
	  if (nManualRFI >= MAX_RFI)
	    {printf("ERROR: too many -flag ranges (max %d)\n",MAX_RFI); exit(1);}
	  manual_rfi[nManualRFI].type=1;
	  sscanf(argv[++i],"%lf",&(manual_rfi[nManualRFI].f0));
	  sscanf(argv[++i],"%lf",&(manual_rfi[nManualRFI].f1));
	  nManualRFI++;
	}
      else
	{
	  if (nFiles >= MAX_FILES)
	    {printf("ERROR: too many input files (max %d)\n",MAX_FILES); exit(1);}
	  if (strlen(argv[i]) >= MAX_STRLEN)
	    {printf("ERROR: file name too long (max %d characters): %s\n",MAX_STRLEN-1,argv[i]); exit(1);}
	  strcpy(fname[nFiles++],argv[i]);
	}
    }

  if (fromFlag==1)
    {
      fromBand = loadFromFlags(fromFileName,&nFromBand);
      printf("Loaded flags for %d band(s) from %s\n",nFromBand,fromFileName);
    }

  if (calJump > 0)
    {
      calJumpMax    = (float *)calloc((size_t)nFiles*CALJUMP_MAXBAND,sizeof(float));
      calJumpMedian = (float *)calloc(CALJUMP_MAXBAND,sizeof(float));
      calJumpLevels(fname,nFiles,calJump,calJumpMax,calJumpMedian);
    }

  for (ii=0;ii<nFiles;ii++)
    {
      printf("Processing: %s\n",fname[ii]);
      sdhdf_initialiseFile(inFile);
      sdhdf_openFile(fname[ii],inFile,1);
      sdhdf_loadMetaData(inFile);
      sdhdf_formOutputFilename(inFile->fname,extension,oname);
      printf(" .... output filename: %s\n",oname);

      // Copy the input file to the output file
      sdhdf_initialiseFile(outFile);
      printf("Finished initalise\n");
      sdhdf_openFile(oname,outFile,3);
      printf("Finished file open\n");
      sdhdf_addHistory(inFile->history,inFile->nHistory,"sdhdf_autoFlag","INSPECTA software to add flags automatically",args);
      inFile->nHistory++;
      sdhdf_writeHistory(outFile,inFile->history,inFile->nHistory);
      printf("Finished writeHistory\n");


      //      sdhdf_copyRemainder(inFile,outFile,0);      
      //      printf("Finished copying remainder\n");
      //      sdhdf_loadMetaData(outFile);
      //      printf("Finished loading meta data\n");
      // Load the transient and persistent RFI
      if (transientFlag==1)
	sdhdf_loadTransientRFI(transient_rfi,&nTransientRFI,MAX_RFI,inFile->primary[0].telescope);
      if (persistentFlag==1)
	sdhdf_loadPersistentRFI(rfi,&nRFI,MAX_RFI,inFile->primary[0].telescope);

      printf("Have loaded %d persistent RFI signals\n",nRFI);
      printf("            %d transient RFI signals\n",nTransientRFI);
      printf("            %d manually entered RFI signals\n",nManualRFI);
      // Now apply the flag tables
      for (b=0;b<inFile->nBeam;b++)
	{
	  haveFlag=0;
	  nband = inFile->beam[b].nBand;
	  for (i=0;i<nband;i++)
	    {
	      // A waste as don't need always need to load in the data: FIX ME
	      // NOT APPLYING TO ALL SPECTRAL DUMPS **** FIX ME
	      sdhdf_loadBandData(inFile,b,i,1);
	      spectraChanged=0;

	      // Apply the persistent RFI
	      if (persistentFlag == 1)
		flagPersistentRFI(inFile,rfi,nRFI,b,i);
	      if (transientFlag == 1)
		flagTransientRFI(inFile,transient_rfi,nTransientRFI,b,i);
	      if (nManualRFI > 0)
		flagPersistentRFI(inFile,manual_rfi,nManualRFI,b,i);
	      if (nUnflag > 0)
		{
		  // Clear the flags between f0 and f1 MHz (input file, -persistent, -transient, -flag)
		  int s,j,k;
		  int nchan = inFile->beam[b].bandHeader[i].nchan;
		  double freq;
		  for (k=0;k<nUnflag;k++)
		    for (s=0;s<inFile->beam[b].bandHeader[i].ndump;s++)
		      for (j=0;j<nchan;j++)
			{
			  freq = inFile->beam[b].bandData[i].astro_data.freq[s*nchan+j];
			  if (freq > unflag_f0[k] && freq < unflag_f1[k])
			    inFile->beam[b].bandData[i].astro_data.flag[j+s*nchan] = 0;
			}
		}
	      if (narrowFlag == 1)
		flagNarrowRFI(inFile,b,i);
	      if (autoFlagDump == 1)
		flagAutoDump(inFile,autoFlagDump_sigma,b,i,autoFlagInverse,autoFlagOnePol,&spectraChanged);
	      if (fromFlag == 1)
		flagFromFile(inFile,fromBand,nFromBand,b,i);
	      if (calJump > 0)
		{
		  int k = b*inFile->beam[0].nBand + i;
		  float med = (k < CALJUMP_MAXBAND) ? calJumpMedian[k] : 0;
		  float mx  = (k < CALJUMP_MAXBAND) ? calJumpMax[(size_t)ii*CALJUMP_MAXBAND+k] : 0;
		  if (med > 0 && mx > calJump*med)
		    {
		      unsigned long int n = (unsigned long int)inFile->beam[b].bandHeader[i].nchan*inFile->beam[b].bandHeader[i].ndump;
		      memset(inFile->beam[b].bandData[i].astro_data.flag,1,n);
		      printf("WARNING: %s %s: noise-source OFF level %.4g = %.1f x the median of the %d files: band flagged (-calJump %g)\n",
			     fname[ii],inFile->beam[b].bandHeader[i].label,mx,mx/med,nFiles,calJump);
		    }
		}
	      if (resetWeights==1)
		{
		  int k;
		  for (k=0;k<inFile->beam[b].bandHeader[i].nchan;k++)
		    inFile->beam[b].bandData[i].astro_data.dataWeights[k] = 1;
		}
	      // Write out spectra if they have changed
	      if (spectraChanged==1)
		{
		  float *outVals;
		  double *freqVals;
		  int ii,jj,kk;
		  int nchan,npol,ndump;

		  nchan = inFile->beam[b].bandHeader[i].nchan;
		  npol  = inFile->beam[b].bandHeader[i].npol;
		  ndump = inFile->beam[b].bandHeader[i].ndump;
		  
		  outVals  = (float *)malloc(sizeof(float)*nchan*npol*ndump);
		  freqVals = (double *)malloc(sizeof(double)*nchan);
		  printf("nchan, npol, ndump = %d, %d, %d\n",nchan,npol,ndump);
		  for (ii=0;ii<ndump;ii++)
		    {
		      for (jj=0;jj<npol;jj++)
			{
			  for (kk=0;kk<nchan;kk++)
			    {
			      if (ii==0 && jj==0)
				freqVals[kk] = inFile->beam[b].bandData[i].astro_data.freq[kk];
			      if (jj==0) outVals[ii*npol*nchan+jj*nchan+kk] = inFile->beam[b].bandData[i].astro_data.pol1[ii*nchan+kk];
			      else if (jj==1) outVals[ii*npol*nchan+jj*nchan+kk] = inFile->beam[b].bandData[i].astro_data.pol2[ii*nchan+kk];
			      else if (jj==2) outVals[ii*npol*nchan+jj*nchan+kk] = inFile->beam[b].bandData[i].astro_data.pol3[ii*nchan+kk];
			      else if (jj==3) outVals[ii*npol*nchan+jj*nchan+kk] = inFile->beam[b].bandData[i].astro_data.pol4[ii*nchan+kk];
			    }
			}
		    }
		  printf("Modified the spectra: re-writing the spectra to disk\n");
		  sdhdf_copyAttributes(inFile->beam[b].bandData[i].astro_obsHeaderAttr,inFile->beam[b].bandData[i].nAstro_obsHeaderAttributes,dataAttributes,&nDataAttributes);
		  sdhdf_copyAttributes(inFile->beam[b].bandData[i].astro_obsHeaderAttr_freq,inFile->beam[b].bandData[i].nAstro_obsHeaderAttributes_freq,freqAttributes,&nFreqAttributes);
		  printf("Writing data %s %s\n",inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label);
		  sdhdf_writeSpectrumData(outFile,inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label,b,i,outVals,
					  freqVals,1,nchan,1,npol,ndump,0,dataAttributes,nDataAttributes,freqAttributes,nFreqAttributes);
		  printf("Finished writing data\n");
		  free(outVals);
		  free(freqVals);
		}
	      

	    }
	}
      printf("Closing input file\n");
      sdhdf_copyRemainder(inFile,outFile,0);      
      printf("Finished copying remainder\n");
      sdhdf_loadMetaData(outFile);
      printf("Finished loading meta data\n");
      for (b=0;b<inFile->nBeam;b++)
	{
	  for (i=0;i<nband;i++)
	    {
	      sdhdf_writeDataWeights(outFile,b,i,inFile->beam[b].bandData[i].astro_data.dataWeights,inFile->beam[b].bandHeader[i].nchan,inFile->beam[b].bandHeader[i].ndump,inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label);
	      sdhdf_writeFlags(outFile,b,i,inFile->beam[b].bandData[i].astro_data.flag,inFile->beam[b].bandHeader[i].nchan,inFile->beam[b].bandHeader[i].ndump,inFile->beamHeader[b].label,inFile->beam[b].bandHeader[i].label);
	      sdhdf_releaseBandData(inFile,b,i,1);
	      printf("Complete band %d\n",i);

	    }
	  printf("Complete beam %d\n",b);

	}
      sdhdf_closeFile(inFile);
      printf("Closing output file\n");
      sdhdf_closeFile(outFile);	  
      
    }

  free(inFile);
  free(outFile);
  free(calJumpMax); free(calJumpMedian);
  for (i=0;i<nFromBand;i++)
    free(fromBand[i].flag);
  free(fromBand);
}

fromBandStruct *loadFromFlags(char *fname,int *nFromBand)
{
  sdhdf_fileStruct *fromFile;
  fromBandStruct *from;
  int b,i,j,s,n=0,nTot=0;

  if (!(fromFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >fromFile<\n");
      exit(1);
    }
  sdhdf_initialiseFile(fromFile);
  if (sdhdf_openFile(fname,fromFile,1)==-1)
    {
      printf("ERROR: unable to open -from file >%s<\n",fname);
      exit(1);
    }
  sdhdf_loadMetaData(fromFile);
  for (b=0;b<fromFile->nBeam;b++)
    nTot += fromFile->beam[b].nBand;
  from = (fromBandStruct *)malloc(sizeof(fromBandStruct)*nTot);
  for (b=0;b<fromFile->nBeam;b++)
    {
      for (i=0;i<fromFile->beam[b].nBand;i++)
	{
	  int nchan = fromFile->beam[b].bandHeader[i].nchan;
	  int ndump = fromFile->beam[b].bandHeader[i].ndump;
	  sdhdf_spectralDumpsStruct *d;

	  sdhdf_loadBandData(fromFile,b,i,1);
	  d = &(fromFile->beam[b].bandData[i].astro_data);
	  from[n].beam  = b;
	  from[n].nchan = nchan;
	  from[n].f0    = d->freq[0];
	  from[n].df    = (nchan > 1) ? (d->freq[nchan-1]-d->freq[0])/(nchan-1) : 0;
	  from[n].flag  = (unsigned char *)calloc(nchan,sizeof(unsigned char));
	  for (s=0;s<ndump;s++)
	    for (j=0;j<nchan;j++)
	      if (d->flag[(long)s*nchan+j]) from[n].flag[j]=1;
	  sdhdf_releaseBandData(fromFile,b,i,1);
	  n++;
	}
    }
  sdhdf_closeFile(fromFile);
  free(fromFile);
  *nFromBand = n;
  return from;
}

// Flag every channel (all spectral dumps) of band i, beam b whose frequency falls on a
// flagged channel of the -from file
void flagFromFile(sdhdf_fileStruct *inFile,fromBandStruct *from,int nFromBand,int b,int i)
{
  int j,s,k,nFlag=0;
  int nchan = inFile->beam[b].bandHeader[i].nchan;

  for (s=0;s<inFile->beam[b].bandHeader[i].ndump;s++)
    {
      for (j=0;j<nchan;j++)
	{
	  double freq = inFile->beam[b].bandData[i].astro_data.freq[(long)s*nchan+j];
	  for (k=0;k<nFromBand;k++)
	    {
	      long idx;
	      if (from[k].beam != b || from[k].df == 0) continue;
	      idx = lround((freq - from[k].f0)/from[k].df);
	      if (idx < 0 || idx >= from[k].nchan) continue;
	      if (from[k].flag[idx])
		{
		  if (!inFile->beam[b].bandData[i].astro_data.flag[(long)s*nchan+j]) nFlag++;
		  flagDataPoint(inFile,b,i,j,s);
		}
	      break;
	    }
	}
    }
  printf("Flagged %d channel(s) from the -from file in band %s\n",nFlag,inFile->beam[b].bandHeader[i].label);
}

void flagDataPoint(sdhdf_fileStruct *inFile,int b,int i,int j,int s)
{
  inFile->beam[b].bandData[i].astro_data.flag[j+s*inFile->beam[b].bandHeader[i].nchan]=1;
}

// The value tested for channel j of dump s: AA+BB, or one polarisation (-autoFlagDumpOnePol)
static float autoDumpValue(sdhdf_fileStruct *inFile,int b,int i,int j,int s,int eachPol)
{
  long k = j + (long)s*inFile->beam[b].bandHeader[i].nchan;
  sdhdf_spectralDumpsStruct *d = &(inFile->beam[b].bandData[i].astro_data);
  if (eachPol==1) return d->pol1[k];
  if (eachPol==2) return d->pol2[k];
  return d->pol1[k] + d->pol2[k];
}

// Reject dump s: flag it, or with -autoFlagDumpOnePol zero that polarisation and mark
// the spectra for re-writing
static void autoDumpReject(sdhdf_fileStruct *inFile,int b,int i,int s,int eachPol,int *spectraChanged)
{
  int j,nchan = inFile->beam[b].bandHeader[i].nchan;
  sdhdf_spectralDumpsStruct *d = &(inFile->beam[b].bandData[i].astro_data);
  for (j=0;j<nchan;j++)
    {
      long k = j + (long)s*nchan;
      if (eachPol==1)      {d->pol1[k]=0; *spectraChanged=1;}
      else if (eachPol==2) {d->pol2[k]=0; *spectraChanged=1;}
      else d->flag[k]=1;
    }
}

void flagAutoDump(sdhdf_fileStruct *inFile,float autoFlagDump_sigma,int b,int i,int inverse,int eachPol,int *spectraChanged)
{
  // Default: flag spectral dumps whose SPECTRAL SHAPE departs from the band's median shape by
  // more than sigma x the robust spread (1.4826 x MAD) of that departure over the
  // dumps.  Each dump is first divided by the band's median spectrum and rescaled by
  // the median of that ratio, so only the shape is left.
  //
  // This used to test the dump's mean power, which is a Tsys cut, not an RFI cut: a
  // bright continuum source raises Tsys and therefore scales the whole band (receiver
  // noise, sky and source all pass the same bandpass), so every on-source dump lands
  // far beyond 3 MAD and is flagged.  At eta Carinae the 20cm multibeam sees 4.5 x the
  // off-source level.  RFI changes the shape of the band, a source does not (bar a slow
  // spectral index across it), so the shape is what separates them.  Median/MAD over
  // the dumps so that a burst lasting many dumps does not hide itself.  A broadband jump
  // that is smooth across the band is invisible here by construction: -calJump is the
  // test for that.
  //
  // -autoFlagDumpInverse (inverse=1) keeps the mean-power test: when most dumps are bad
  // the median shape is the bad one, so the shape cannot pick out the few good dumps.
  // Every dump is flagged except those whose mean power is below mean - sigma x sdev.
  //
  // -autoFlagDumpOnePol (eachPol=1 or 2) tests that polarisation alone and zeroes it in
  // a rejected dump instead of flagging the dump.
  int s,j,n=0,nc;
  int ndump = inFile->beam[b].bandHeader[i].ndump;
  int nchan = inFile->beam[b].bandHeader[i].nchan;
  float *ref=NULL,*work=NULL,*chan=NULL,*dev=NULL,*sorted=NULL;
  float dmed,dmad,a;
  double x;
  unsigned char *fl = inFile->beam[b].bandData[i].astro_data.flag;

  if (inverse==1)
    {
      double v=0,v2=0,meanDump,sdevDump;
      int nGood=0;
      if (ndump < 2) return;
      dev = (float *)malloc(sizeof(float)*ndump);
      for (s=0;s<ndump;s++)
	{
	  x=0; nc=0;
	  for (j=0;j<nchan;j++)
	    if (fl[j+(long)s*nchan] == 0) {x += autoDumpValue(inFile,b,i,j,s,eachPol); nc++;}
	  dev[s] = (nc > 0) ? x/nc : NAN;
	  if (nc > 0) {v += dev[s]; v2 += dev[s]*dev[s]; nGood++;}
	  printf("Spectral dump %d mean value = %g\n",s,dev[s]);
	}
      if (nGood < 2) {free(dev); return;}
      meanDump = v/nGood;
      sdevDump = sqrt(fmax(v2/nGood - meanDump*meanDump,0));
      printf("Band %d: dump mean power %g, sdev %g (inverse technique)\n",i,meanDump,sdevDump);
      for (s=0;s<ndump;s++)
	if (!isnan(dev[s]) && dev[s] > meanDump - autoFlagDump_sigma*sdevDump)
	  {
	    printf("Flagging spectral dump %d in band %d because of noise level (inverse technique)\n",s,i);
	    autoDumpReject(inFile,b,i,s,eachPol,spectraChanged);
	  }
      free(dev);
      return;
    }

  if (ndump < 3 || nchan < MINCHAN_SHAPE) return;

  dev    = (float *)malloc(sizeof(float)*ndump);
  sorted = (float *)malloc(sizeof(float)*ndump);
  chan   = (float *)malloc(sizeof(float)*ndump);
  ref    = (float *)malloc(sizeof(float)*nchan);
  work   = (float *)malloc(sizeof(float)*nchan);
  if (!dev || !sorted || !chan || !ref || !work)
    {
      printf("WARNING: flagAutoDump: out of memory, band %d not checked\n",i);
      free(dev); free(sorted); free(chan); free(ref); free(work);
      return;
    }

  // 1. the band's median spectrum, channel by channel over the dumps
  for (j=0;j<nchan;j++)
    {
      nc=0;
      for (s=0;s<ndump;s++)
	{
	  if (fl[j+s*nchan] == 0)
	    chan[nc++] = autoDumpValue(inFile,b,i,j,s,eachPol);
	}
      ref[j] = (nc > 0) ? medianInPlace(chan,nc) : NAN;
    }

  // 2. per dump: the robust scale (median over channels of the ratio to that
  //    median spectrum), then the MEAN fractional departure once the scale is
  //    divided out.  A mean, not a median: RFI is often confined to a few
  //    channels out of thousands, which a median would not see at all, while a
  //    mean integrates it the way the old mean-power test did.  Taking the scale
  //    from the ratio rather than from the dump's own level matters -- the level
  //    of a structured bandpass is not a stable estimator, and an error in it
  //    looks like a shape change.
  for (s=0;s<ndump;s++)
    {
      dev[s] = NAN;
      nc=0;
      for (j=0;j<nchan;j++)
	{
	  if (fl[j+s*nchan] == 0 && !isnan(ref[j]) && ref[j] > 0)
	    work[nc++] = autoDumpValue(inFile,b,i,j,s,eachPol)/ref[j];
	}
      if (nc < MINCHAN_SHAPE) continue;
      a = medianInPlace(work,nc);                  // sorts work; ratios recomputed below
      if (!(a > 0)) continue;
      x=0; nc=0;
      for (j=0;j<nchan;j++)
	{
	  if (fl[j+s*nchan] == 0 && !isnan(ref[j]) && ref[j] > 0)
	    {
	      x += fabs(autoDumpValue(inFile,b,i,j,s,eachPol)/(ref[j]*a) - 1.0);
	      nc++;
	    }
	}
      dev[s] = x/(double)nc;
    }

  // 3. reject the dumps whose departure is an outlier among the dumps
  for (s=0;s<ndump;s++)
    if (!isnan(dev[s])) sorted[n++] = dev[s];
  if (n < 3)
    {
      free(dev); free(sorted); free(chan); free(ref); free(work);
      return;
    }
  dmed = medianInPlace(sorted,n);
  for (s=0;s<n;s++) sorted[s] = fabs(sorted[s] - dmed);
  dmad = 1.4826*medianInPlace(sorted,n);
  printf("Band %d: dump shape departure median %g, robust sdev %g\n",i,dmed,dmad);

  if (dmad > 0)
    {
      for (s=0;s<ndump;s++)
	{
	  if (!isnan(dev[s]) && dev[s] > dmed + autoFlagDump_sigma*dmad)
	    {
	      printf("Flagging spectral dump %d in band %d: shape %.1f sigma from the band median shape\n",
		     s,i,(dev[s]-dmed)/dmad);
	      autoDumpReject(inFile,b,i,s,eachPol,spectraChanged);
	    }
	}
    }
  free(dev); free(sorted); free(chan); free(ref); free(work);
}

void flagPersistentRFI(sdhdf_fileStruct *inFile,sdhdf_rfi *rfi,int nRFI,int b,int i)
{
  int k,s,j;
  double freq;
  int haveFlag;
  
  for (k=0;k<nRFI;k++)
    {
      // Is this RFI within the band?
      if ((rfi[k].f0 > inFile->beam[b].bandHeader[i].f0 && rfi[k].f0 < inFile->beam[b].bandHeader[i].f1)
	  || (rfi[k].f1 > inFile->beam[b].bandHeader[i].f0 && rfi[k].f1 < inFile->beam[b].bandHeader[i].f1)
	  || (rfi[k].f0 <= inFile->beam[b].bandHeader[i].f0 && rfi[k].f1 >= inFile->beam[b].bandHeader[i].f1)) // or covers the whole band
	{
	  // Now zap from each sub-band
	  printf("Processing persistent RFI: %s (%g to %g)\n",rfi[k].description,rfi[k].f0,rfi[k].f1);
	  haveFlag=0;
	  for (s=0;s<inFile->beam[b].bandHeader[i].ndump;s++)
	    {
	      for (j=0;j<inFile->beam[b].bandHeader[i].nchan;j++)
		{
		  freq = inFile->beam[b].bandData[i].astro_data.freq[s*inFile->beam[b].bandHeader[i].nchan+j];
		  if (freq > rfi[k].f0 && freq < rfi[k].f1)
		    {
		      flagDataPoint(inFile,b,i,j,s);
		      haveFlag=1;
		    }
		}				      
	    }
	  if (haveFlag==1)
	    printf(" ... have flagged this RFI\n");
	  
	}
    }
}

void flagTransientRFI(sdhdf_fileStruct *inFile,sdhdf_transient_rfi *transient_rfi,int nTransientRFI,int b,int i)
{
  int j,k,s;
  double v1,v2,v3;
  int n1,n2;
  int flagIt=0;
  double freq;
  double sumPol=0;
  // ii, b, i (band)
  for (k=0;k<nTransientRFI;k++)
    {
      // Is this RFI within the band?
      if ((transient_rfi[k].f0 > inFile->beam[b].bandHeader[i].f0 && transient_rfi[k].f0 < inFile->beam[b].bandHeader[i].f1)
	  || (transient_rfi[k].f1 > inFile->beam[b].bandHeader[i].f0 && transient_rfi[k].f1 < inFile->beam[b].bandHeader[i].f1)
	  || (transient_rfi[k].f0 <= inFile->beam[b].bandHeader[i].f0 && transient_rfi[k].f1 >= inFile->beam[b].bandHeader[i].f1)) // or covers the whole band
	{
	  // Now zap from each sub-band
	  printf("Checking transient RFI: %s comparing %g -> %g with %g -> %g, type = %d\n",transient_rfi[k].description,
		 transient_rfi[k].f0,transient_rfi[k].f1,transient_rfi[k].f2,transient_rfi[k].f3,transient_rfi[k].type);
	  for (s=0;s<inFile->beam[b].bandHeader[i].ndump;s++)
	    {
	      v1 = v2 = v3 = 0;
	      
	      n1=n2=0;
	      flagIt=0;
	      for (j=0;j<inFile->beam[b].bandHeader[i].nchan;j++)
		{
		  freq = inFile->beam[b].bandData[i].astro_data.freq[s*inFile->beam[b].bandHeader[i].nchan+j];
		  if (freq > transient_rfi[k].f0 && freq < transient_rfi[k].f1)
		    {
		      sumPol = (inFile->beam[b].bandData[i].astro_data.pol1[j+s*inFile->beam[b].bandHeader[i].nchan] 
				+ inFile->beam[b].bandData[i].astro_data.pol2[j+s*inFile->beam[b].bandHeader[i].nchan]);
		      if (transient_rfi[k].type == 1 && v1 < sumPol) v1 = sumPol;
		      else if (transient_rfi[k].type == 2) v1 += sumPol;
		      n1 ++;
		    }
		  if (freq > transient_rfi[k].f2 && freq < transient_rfi[k].f3)
		    {
		      sumPol = (inFile->beam[b].bandData[i].astro_data.pol1[j+s*inFile->beam[b].bandHeader[i].nchan] 
				+ inFile->beam[b].bandData[i].astro_data.pol2[j+s*inFile->beam[b].bandHeader[i].nchan]);
		      v2 +=  sumPol;
		      n2 ++;
		    }
		}
	      if (n2 == 0) continue; // no comparison channels in this dump
	      if (transient_rfi[k].type == 2 && n1 > 0) v1/=(double)n1;
	      v2/=(double)n2;
	      
	      
	      if (v1 > transient_rfi[k].threshold*v2)
		{
		  flagIt=1;
		  printf("Flagging dump %d, comparing %g and %g (%d %d)\n",s,v1,v2,n1,n2);
		}
	      else
		printf("**Not** flagging dump %d, comparing %g and %g (%d %d)\n",s,v1,v2,n1,n2);
	      if (flagIt==1) // Do the flagging if necessary
		{
		
		  for (j=0;j<inFile->beam[b].bandHeader[i].nchan;j++)
		    {
		      // FIX ME: using [0] for frequency dump
		      freq = inFile->beam[b].bandData[i].astro_data.freq[s*inFile->beam[b].bandHeader[i].nchan+j];
		      if (freq > transient_rfi[k].f0 && freq < transient_rfi[k].f1)
			{
			  flagDataPoint(inFile,b,i,j,s);
			}
		    }					  
		}
	    }
	}
    }
}

void flagNarrowRFI(sdhdf_fileStruct *inFile,int b,int i)
{
  int j,k,s;
  int j0,j1,j2,j3;
  double v1,v2,v3;
  double mean,sdev;
  int n1,n2;
  int flagIt=0;
  double freq;
  double sumPol=0;
  int blSamples  = 4;
  int rfiSamples = 1;
  // ii, b, i (band)



  printf("Flagging narrow spectral features\n");
  

  for (s=0;s<inFile->beam[b].bandHeader[i].ndump;s++)
    {
      
      n1=n2=0;
      flagIt=0;
      for (j=0;j<inFile->beam[b].bandHeader[i].nchan;j++)
	{
	  sumPol = (inFile->beam[b].bandData[i].astro_data.pol1[j+s*inFile->beam[b].bandHeader[i].nchan] 
		    + inFile->beam[b].bandData[i].astro_data.pol2[j+s*inFile->beam[b].bandHeader[i].nchan]);
	  v1 = sumPol;
	  j0 = j-blSamples;
	  if (j0 < 0) j0 = 0;
	  j1 = j-1;
	  if (j1 < 0) j1 = 0;
	  j2 = j+rfiSamples;
	  j3 = j2+blSamples;
	  if (j2 > inFile->beam[b].bandHeader[i].nchan) j2 = inFile->beam[b].bandHeader[i].nchan;
	  if (j3 > inFile->beam[b].bandHeader[i].nchan) j3 = inFile->beam[b].bandHeader[i].nchan;
	  
	  // Flagged channels are left out of the comparison windows
	  n1 = n2 = 0;
	  v2 = v3 = 0;

	  for (k=j0;k<j1;k++)
	    {
	      if (inFile->beam[b].bandData[i].astro_data.flag[k+s*inFile->beam[b].bandHeader[i].nchan]) continue;
	      sumPol = (inFile->beam[b].bandData[i].astro_data.pol1[k+s*inFile->beam[b].bandHeader[i].nchan] 
			+ inFile->beam[b].bandData[i].astro_data.pol2[k+s*inFile->beam[b].bandHeader[i].nchan]);
	      v2 += sumPol;
	      v3 += pow(sumPol,2);
	      n1++;
	    }
	  for (k=j2;k<j3;k++)
	    {
	      if (inFile->beam[b].bandData[i].astro_data.flag[k+s*inFile->beam[b].bandHeader[i].nchan]) continue;
	      sumPol = (inFile->beam[b].bandData[i].astro_data.pol1[k+s*inFile->beam[b].bandHeader[i].nchan] 
			+ inFile->beam[b].bandData[i].astro_data.pol2[k+s*inFile->beam[b].bandHeader[i].nchan]);
	      v2 += sumPol;
	      v3 += pow(sumPol,2);
	      n1++;
	    }
	  if (n1 == 0) continue; // no unflagged channels either side
	  mean = v2/(double)n1;
	  sdev = sqrt(1./(double)n1*v3 - pow(1.0/(double)n1 * v2,2));
	  //	  printf("CHECKING NARROW: %g %g %g %d (V2 = %g, %g)\n",v1,mean,sdev,n1,v2,v3);
		
	  if (v1 > mean + 5*sdev) // FIX SDEV
	    flagDataPoint(inFile,b,i,j,s);	    
	}
    }
}

// Noise-source OFF level of one band in one calibration dump k: the median over channels of
// (AA+BB)/2 (non-finite and non-positive channels left out; NAN if none)
static float calJumpLevel(sdhdf_fileStruct *inFile,int b,int i,int k)
{
  int j,n=0;
  int nchan = inFile->beam[b].calBandHeader[i].nchan;
  sdhdf_spectralDumpsStruct *off = &inFile->beam[b].bandData[i].cal_off_data;
  float *v = (float *)malloc(sizeof(float)*nchan),med;
  for (j=0;j<nchan;j++)
    {
      float x = 0.5*(off->pol1[k*nchan+j] + off->pol2[k*nchan+j]);
      if (isfinite(x) && x > 0) v[n++] = x;
    }
  if (n==0) {free(v); return NAN;}
  qsort(v,n,sizeof(float),cmpFloat);
  med = (n%2) ? v[n/2] : 0.5*(v[n/2-1]+v[n/2]);
  free(v);
  return med;
}

// -calJump <factor>: a broadband power jump (interference or a transient) raises the whole
// spectrum, and with it the noise-source OFF level, while the noise-source step stays normal; once
// calibrated such data reach many times the true value. Flagging by total power
// (-autoFlagDump) cannot be used where a bright source is mapped, since the source raises the
// total power too (a 15 Jy source on a 35 Jy system: +40%). This pass reads the noise-source
// OFF data of every input file, takes for each band the median level over all calibration dumps
// of all files, and records each file's highest level: bands of files above <factor> x that
// median are flagged entirely. Give all files of a session in one call (with one file the
// reference is that file's own median, so only a jump in part of it can be seen).
static void calJumpLevels(char fname[][MAX_STRLEN],int nFiles,float factor,float *fileMax,float *bandMedian)
{
  int ii,b,i,k,kb;
  int nAlloc[CALJUMP_MAXBAND]={0},nVal[CALJUMP_MAXBAND]={0};
  float *val[CALJUMP_MAXBAND]={NULL};
  sdhdf_fileStruct *f = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct));

  printf("-calJump %g: reading the noise-source OFF levels of %d files\n",factor,nFiles);
  for (ii=0;ii<nFiles;ii++)
    {
      sdhdf_initialiseFile(f);
      if (sdhdf_openFile(fname[ii],f,1)==-1) continue;
      sdhdf_loadMetaData(f);
      for (b=0;b<f->nBeam;b++)
	for (i=0;i<f->beam[b].nBand;i++)
	  {
	    kb = b*f->beam[0].nBand + i;
	    if (kb >= CALJUMP_MAXBAND || f->beam[b].calBandHeader[i].ndump <= 0) continue;
	    sdhdf_loadBandData(f,b,i,3);
	    for (k=0;k<f->beam[b].calBandHeader[i].ndump;k++)
	      {
		float x = calJumpLevel(f,b,i,k);
		if (!isfinite(x)) continue;
		if (x > fileMax[(size_t)ii*CALJUMP_MAXBAND+kb]) fileMax[(size_t)ii*CALJUMP_MAXBAND+kb] = x;
		if (nVal[kb] == nAlloc[kb])
		  {
		    nAlloc[kb] = nAlloc[kb] ? 2*nAlloc[kb] : 256;
		    val[kb] = (float *)realloc(val[kb],sizeof(float)*nAlloc[kb]);
		  }
		val[kb][nVal[kb]++] = x;
	      }
	  }
      sdhdf_closeFile(f);
    }
  for (kb=0;kb<CALJUMP_MAXBAND;kb++)
    {
      if (nVal[kb]==0) continue;
      qsort(val[kb],nVal[kb],sizeof(float),cmpFloat);
      bandMedian[kb] = (nVal[kb]%2) ? val[kb][nVal[kb]/2] : 0.5*(val[kb][nVal[kb]/2-1]+val[kb][nVal[kb]/2]);
      free(val[kb]);
    }
  free(f);
}
