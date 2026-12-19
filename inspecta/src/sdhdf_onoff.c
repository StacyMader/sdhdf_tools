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
// Software to provide a quick-look at the data within a SDHDF file.
//
// Usage:
// sdhdf_onoff -on <filename> -off <filename>
//
//

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "inspecta.h"
#include "hdf5.h"

#define VNUM "v2.0"
#define MAX_FILES_BATCH 1024

void help()
{
  printf("\nsdhdf_onoff       %s\n",VNUM);
  printf("INSPECTA version: %s\n",SOFTWARE_VER);
  printf("Author:           George Hobbs\n");
  printf("Software to produce (ON-OFF)/OFF spectra\n");

  printf("\n\nCommand line arguments:\n\n");
  printf("-h                This help\n");
  printf("-batch <filename> Read filenames from the file specified\n");
  printf("-on <filename>    SDHDF file corresponding to 'ON' source pointing\n");
  printf("-off <filename>   SDHDF file corresponding to 'OFF' source pointing\n");
  printf("-o <filename>     Output SDHDF file containing (ON-OFF)/OFF\n");
  printf("-subtract         Format ON-OFF, instead of (ON-OFF)/OFF\n");
  printf("-unit <str>       Set the output UNIT attribute (e.g. K when -sclA/-sclB scale by Tsys).\n");
  printf("                  Default: (ON-OFF)/OFF etc. for the quotients, the input unit for -subtract\n");
  printf("\nEvery ON spectral dump is processed. The OFF must have 1 dump (used for every ON dump)\n");
  printf("or the same number as the ON (paired dump by dump). OFF bands are matched to ON bands by\n");
  printf("frequency. Output flags are the ON and OFF flags combined, plus any channel with no finite result.\n");

  printf("\nExample:\n\n");
  printf("sdhdf_onoff -on on.hdf.T -off off.hdf.T -o diff.hdf\n");
  
  exit(1);
}

void determineOffSourceScale(float *freqOffScl,float *offSclA,float *offSclB,int n,double freq,float *sclA2,float *sclB2);

int main(int argc,char *argv[])
{
  int i,j,k,p,ii,b;
  char fnameOn[MAX_FILES_BATCH][MAX_STRLEN];
  char fnameOff[MAX_FILES_BATCH][MAX_STRLEN];
  char outFileName[MAX_FILES_BATCH][MAX_STRLEN];
  char defineOn[MAX_STRLEN];
  char defineOff[MAX_STRLEN];
  char defineOutFileName[MAX_STRLEN];
  char batchFileName[MAX_STRLEN];
  int batch=0;
  int nFiles=0;
  sdhdf_fileStruct *onFile;
  sdhdf_fileStruct *offFile;
  sdhdf_fileStruct *outFile;
  sdhdf_bandHeaderStruct *inBandParams;  
  //  spectralDumpStruct spectrumOn;
  //  spectralDumpStruct spectrumOff;
  float *out_data;
  double *freq;
  long nchan,npol,ndump;
  float sclA=1.0;
  float sclB=1.0;
  char scaleOff[128]="NULL";
  char unit[MAX_STRLEN]="NULL";


  sdhdf_attributes_struct dataAttributes[MAX_ATTRIBUTES];
  sdhdf_attributes_struct freqAttributes[MAX_ATTRIBUTES];
  int nDataAttributes=0;
  int nFreqAttributes=0;

  
  float freqOffScl[8192];
  float offSclA[8192];
  float offSclB[8192];
  int nOffScl=0;
  float sclA2=1.0,sclB2=1.0;

  int procType=1;
  int setOutFile=0;
  
  FILE *fout;

  if (argc==1)
    help();

  printf("Starting\n");
  // help();

  if (!(onFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >onFile<\n");
      exit(1);
    }
  if (!(offFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >offFile<\n");
      exit(1);
    }
  if (!(outFile = (sdhdf_fileStruct *)malloc(sizeof(sdhdf_fileStruct))))
    {
      printf("ERROR: unable to allocate sufficient memory for >outFile<\n");
      exit(1);
    }

  for (i=1;i<argc;i++)
    {       
      if (strcmp(argv[i],"-on")==0)
	strcpy(fnameOn[0],argv[++i]);	
      else if (strcmp(argv[i],"-h")==0)
	{
	  help();
	  exit(1);
	    
	}
      else if (strcmp(argv[i],"-off")==0)
	strcpy(fnameOff[0],argv[++i]);	
      else if (strcmp(argv[i],"-sclA")==0)
	sscanf(argv[++i],"%f",&sclA);
      else if (strcmp(argv[i],"-sclB")==0)
	sscanf(argv[++i],"%f",&sclB);
      else if (strcmp(argv[i],"-subtract")==0)
	procType=2;
      else if (strcmp(argv[i],"-1div")==0)
	procType=3;
      else if (strcmp(argv[i],"-div")==0)
	procType=4;
      else if (strcmp(argv[i],"-scaleOff")==0)
	strcpy(scaleOff,argv[++i]);
      else if (strcmp(argv[i],"-unit")==0)
	strcpy(unit,argv[++i]);
      else if (strcmp(argv[i],"-h")==0) // Should actually free memory
	exit(1);
      else if (strcmp(argv[i],"-batch")==0)
	{
	  batch=1;
	  strcpy(batchFileName,argv[++i]);
	}
      else if (strcmp(argv[i],"-o")==0)
	{strcpy(outFileName[0],argv[++i]); setOutFile=1;}
    }

  if (strcmp(scaleOff,"NULL")!=0)
    {
      FILE *fin;
      fin = fopen(scaleOff,"r");
      nOffScl=0;
      while (!feof(fin))
	{
	  if (fscanf(fin,"%f %f %f",&freqOffScl[nOffScl],&offSclA[nOffScl],&offSclB[nOffScl])==3)
	    nOffScl++;
	}
      fclose(fin);
      printf("Loaded %d values for the off source system noise/temperature\n",nOffScl);
    }

  
  if (batch==0)
    nFiles=1;
  else
    {
      char line[4096];
      FILE *fin;
      nFiles=0;
      fin = fopen(batchFileName,"r");
      while (!feof(fin))
	{
	  if (fgets(line,4096,fin)!=NULL)
	    //	  if (fscanf(fin,"%s %s %s",fnameOn[nFiles],fnameOff[nFiles],outFileName[nFiles])==3)
	    {
	      sscanf(line,"%s %s %s",fnameOn[nFiles],fnameOff[nFiles],outFileName[nFiles]);
	      nFiles++;
	      setOutFile=1;
	      if (nFiles == MAX_FILES_BATCH)
		{
		  printf("ERROR: Need to increase MAX_FILES_BATCH in sdhdf_onoff.c\n");
		  printf("Currently the maximum number of files is set to %d\n",MAX_FILES_BATCH);
		  exit(1);
		}
	    }
	}
      fclose(fin);
      printf("Loaded %d entires from %s\n",nFiles,batchFileName);
    }

  if (setOutFile==0)
    {
      printf("ERROR: Please set an output file name using the -o command line option\n");
      exit(1);
    }
  
  for (ii=0;ii<nFiles;ii++)
    {
      printf("Processing files: %s %s %s\n",fnameOn[ii],fnameOff[ii],outFileName[ii]);
      sdhdf_initialiseFile(onFile);
      sdhdf_initialiseFile(offFile);
      sdhdf_initialiseFile(outFile);
      sdhdf_openFile(outFileName[ii],outFile,3);         
      sdhdf_openFile(fnameOn[ii],onFile,1);
      sdhdf_openFile(fnameOff[ii],offFile,1);
      sdhdf_loadMetaData(onFile);
      sdhdf_loadMetaData(offFile);
      if (offFile->nBeam < onFile->nBeam)
	{
	  printf("ERROR: OFF file %s has %d beam(s), ON file %s has %d\n",fnameOff[ii],offFile->nBeam,fnameOn[ii],onFile->nBeam);
	  exit(1);
	}
      for (b=0;b<onFile->nBeam;b++)
	{
	  for (i=0;i<onFile->beam[b].nBand;i++)
	    {
	      int j,d,dOff,ndumpOff;
	      unsigned char *out_flag;
	      float *onP[4],*offP[4];
	      sdhdf_spectralDumpsStruct *on,*off;

	      printf("Processing band: %d\n",i);
	      j = sdhdf_findMatchingBand(onFile,b,i,offFile);
	      if (j < 0)
		{
		  printf("ERROR: no band in OFF file %s matches ON band %s (%.6f-%.6f MHz, %d channels)\n",fnameOff[ii],
			 onFile->beam[b].bandHeader[i].label,onFile->beam[b].bandHeader[i].f0,onFile->beam[b].bandHeader[i].f1,
			 onFile->beam[b].bandHeader[i].nchan);
		  exit(1);
		}
	      nchan    = onFile->beam[b].bandHeader[i].nchan;
	      npol     = onFile->beam[b].bandHeader[i].npol;
	      ndump    = onFile->beam[b].bandHeader[i].ndump;
	      ndumpOff = offFile->beam[b].bandHeader[j].ndump;
	      // The OFF is either one reference spectrum for every ON dump, or paired with the ON dump by dump
	      if (ndumpOff != 1 && ndumpOff != ndump)
		{
		  printf("ERROR: OFF band %s has %d dumps, ON band %s has %d. Need 1 OFF dump (e.g. sdhdf_modify -T) or the same number\n",
			 offFile->beam[b].bandHeader[j].label,ndumpOff,onFile->beam[b].bandHeader[i].label,(int)ndump);
		  exit(1);
		}
	      if (offFile->beam[b].bandHeader[j].npol != npol)
		{
		  printf("ERROR: OFF band %s has %d polarisations, ON band %s has %d\n",offFile->beam[b].bandHeader[j].label,
			 offFile->beam[b].bandHeader[j].npol,onFile->beam[b].bandHeader[i].label,(int)npol);
		  exit(1);
		}
	      out_data = (float *)malloc(sizeof(float)*nchan*npol*ndump);
	      out_flag = (unsigned char *)malloc(sizeof(unsigned char)*nchan*ndump);
	      sdhdf_loadBandData(onFile,b,i,1);
	      sdhdf_loadBandData(offFile,b,j,1);
	      on  = &(onFile->beam[b].bandData[i].astro_data);
	      off = &(offFile->beam[b].bandData[j].astro_data);
	      onP[0] = on->pol1;   onP[1] = on->pol2;   onP[2] = on->pol3;   onP[3] = on->pol4;
	      offP[0] = off->pol1; offP[1] = off->pol2; offP[2] = off->pol3; offP[3] = off->pol4;
	      freq = on->freq;

	      for (d=0;d<ndump;d++)
		{
		  dOff = (ndumpOff == 1) ? 0 : d;
		  for (k=0;k<nchan;k++)
		    {
		      long io   = (long)d*nchan + k;
		      long iOff = (long)dOff*nchan + k;
		      unsigned char flag = (on->flag[io] || off->flag[iOff]) ? 1 : 0;

		      sclA2=sclB2 = 1.0;
		      if (npol > 2 && nOffScl>0)
			determineOffSourceScale(freqOffScl,offSclA,offSclB,nOffScl,freq[k],&sclA2,&sclB2);
		      for (p=0;p<npol;p++)
			{
			  // Scale factors apply to the two auto-correlations only, as before
			  float scl = (p==0) ? sclA2*sclA : ((p==1) ? sclB2*sclB : 1.0);
			  float onV  = onP[p][io];
			  float offV = offP[p][iOff];
			  float v;

			  if (procType==1)
			    v = scl*(onV-offV)/offV;
			  else if (procType==2)
			    v = scl*(onV-offV);
			  else if (procType==3)
			    v = scl*onV/(offV-onV);
			  else
			    v = scl*onV/offV;
			  if (!isfinite(v)) // e.g. a zero OFF channel: no valid result here
			    {
			      v = 0;
			      flag = 1;
			    }
			  out_data[(long)d*npol*nchan + (long)p*nchan + k] = v;
			}
		      out_flag[io] = flag;
		    }
		}

	      // Note that this is getting the attributes from the ON file -- really should check if they are the same as in the OFF file
	      sdhdf_copyAttributes(onFile->beam[b].bandData[i].astro_obsHeaderAttr,onFile->beam[b].bandData[i].nAstro_obsHeaderAttributes,dataAttributes,&nDataAttributes);
	      sdhdf_copyAttributes(onFile->beam[b].bandData[i].astro_obsHeaderAttr_freq,onFile->beam[b].bandData[i].nAstro_obsHeaderAttributes_freq,freqAttributes,&nFreqAttributes);

	      // The quotient modes are no longer in the input's units; ON-OFF keeps them
	      if (strcmp(unit,"NULL")!=0)
		sdhdf_setAttributeString(dataAttributes,&nDataAttributes,"UNIT",unit);
	      else if (procType==1)
		sdhdf_setAttributeString(dataAttributes,&nDataAttributes,"UNIT","(ON-OFF)/OFF");
	      else if (procType==3)
		sdhdf_setAttributeString(dataAttributes,&nDataAttributes,"UNIT","ON/(OFF-ON)");
	      else if (procType==4)
		sdhdf_setAttributeString(dataAttributes,&nDataAttributes,"UNIT","ON/OFF");

	      sdhdf_writeSpectrumData(outFile,onFile->beamHeader[b].label,onFile->beam[b].bandHeader[i].label,b,i,out_data,freq,on->nFreqDumps,nchan,1,npol,ndump,0,dataAttributes,nDataAttributes,freqAttributes,nFreqAttributes);
	      // Written here so that sdhdf_copyRemainder() does not copy the ON-only flags over them
	      sdhdf_writeFlags(outFile,b,i,out_flag,nchan,ndump,onFile->beamHeader[b].label,onFile->beam[b].bandHeader[i].label);

	      sdhdf_releaseBandData(onFile,b,i,1);
	      sdhdf_releaseBandData(offFile,b,j,1);
	      free(out_data);
	      free(out_flag);
	    }
	}
      sdhdf_writeHistory(outFile,onFile->history,onFile->nHistory);  

      //
      // Need to copy time stamps etc. from the ON source data
      //
      sdhdf_copyRemainder(onFile,outFile,0);
      //  free(inBandParams);
      
      
      sdhdf_closeFile(onFile);
      sdhdf_closeFile(offFile);
      sdhdf_closeFile(outFile);
    }	
    
  free(onFile);
  free(offFile);
  free(outFile);



}

void determineOffSourceScale(float *freqOffScl,float *offSclA,float *offSclB,int n,double freq,float *sclA2,float *sclB2)
{
  int i;

  for (i=0;i<n-1;i++)
    {
      if (freq <= freqOffScl[i])
	{
	  *sclA2 = offSclA[i]; // Should do an interpolation
	  *sclB2 = offSclB[i];
	  break;
	}
    }
}
