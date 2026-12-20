/*     This file is part of VARTOOLS version 1.31                      */
/*                                                                           */
/*     VARTOOLS is free software: you can redistribute it and/or modify      */
/*     it under the terms of the GNU General Public License as published by  */
/*     the Free Software Foundation, either version 3 of the License, or     */
/*     (at your option) any later version.                                   */
/*                                                                           */
/*     This program is distributed in the hope that it will be useful,       */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of        */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         */
/*     GNU General Public License for more details.                          */
/*                                                                           */
/*     You should have received a copy of the GNU General Public License     */
/*     along with this program.  If not, see <http://www.gnu.org/licenses/>. */
/*                                                                           */
/*     Copyright 2007, 2008, 2009  Joel Hartman                              */
/*                                                                           */
#include "commands.h"
#include "programdata.h"
#include "functions.h"
#include "nonlinfit.h"  /* VARTOOLS_COVARIANCE_KERNEL_* for free_nonlinfit */

void EvaluateInputListVariables(ProgramData *p, int Nlcs);

_Variable *SetupScalarVariable(ProgramData *p, char *varname, int datatype)
{
  _Variable *variable;
  variable = CreateVariable(p, varname, (char) datatype, VARTOOLS_VECTORTYPE_SCALAR, NULL);
  RegisterScalarData(p, variable->dataptr, datatype, 0);
  return variable;
}

void RegisterScalarData(ProgramData *p, void *dataptr, int datatype, int Ncolumns)
{
  if(!p->NScalarData) {
    p->ScalarData = (_ScalarData *) malloc(sizeof(_ScalarData));
  } else {
    p->ScalarData = (_ScalarData *) realloc((p->ScalarData),(p->NScalarData+1)*sizeof(_ScalarData));
  }
  p->ScalarData[p->NScalarData].dataptr = dataptr;
  p->ScalarData[p->NScalarData].datatype = datatype;
  p->ScalarData[p->NScalarData].Ncolumns = Ncolumns;
  p->NScalarData += 1;
}

void MemAllocScalarData(ProgramData *p, int Nthreads)
{
  int i, j, k;
  double **dblptr;
  double ***dbl2ptr;
  int **intptr;
  int ***int2ptr;
  short **shortptr;
  short ***short2ptr;
  char **charptr;
  char ***char2ptr;
  char ***stringptr;
  char ****string2ptr;
  float **floatptr;
  float ***float2ptr;
  long **longptr;
  long ***long2ptr;
  _ScalarData *s;
  int Nc;

  for(i=0; i < p->NScalarData; i++) {
    s = &(p->ScalarData[i]);
    Nc = s->Ncolumns;
    if(Nc <= 0) {
      switch(s->datatype) {
      case VARTOOLS_TYPE_DOUBLE:
	dblptr = (double **) s->dataptr;
	if(((*dblptr) = (double *) malloc(Nthreads * sizeof(double))) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      case VARTOOLS_TYPE_STRING:
	stringptr = (char ***) s->dataptr;
	if(((*stringptr) = (char **) malloc(Nthreads * sizeof(char *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*stringptr)[j]) = (char *) malloc(MAXLEN)) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_INT:
	intptr = (int **) s->dataptr;
	if(((*intptr) = (int *) malloc(Nthreads * sizeof(int))) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      case VARTOOLS_TYPE_SHORT:
	shortptr = (short **) s->dataptr;
	if(((*shortptr) = (short *) malloc(Nthreads * sizeof(short))) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      case VARTOOLS_TYPE_FLOAT:
	floatptr = (float **) s->dataptr;
	if(((*floatptr) = (float *) malloc(Nthreads * sizeof(float))) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      case VARTOOLS_TYPE_LONG:
	longptr = (long **) s->dataptr;
	if(((*longptr) = (long *) malloc(Nthreads * sizeof(long))) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      case VARTOOLS_TYPE_CHAR:
	charptr = (char **) s->dataptr;
	if(((*charptr) = (char *) malloc(Nthreads)) == NULL)
	  vt_error(ERR_MEMALLOC);
	break;
      default:
	vt_error(ERR_BADTYPE);
      }
    } else {
      switch(s->datatype) {
      case VARTOOLS_TYPE_DOUBLE:
	dbl2ptr = (double ***) s->dataptr;
	if(((*dbl2ptr) = (double **) malloc(Nthreads * sizeof(double *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j<Nthreads; j++) {
	  if((((*dbl2ptr)[j]) = (double *) malloc(Nc * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_STRING:
	string2ptr = (char ****) s->dataptr;
	if(((*string2ptr) = (char ***) malloc(Nthreads * sizeof(char **))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*string2ptr)[j]) = (char **) malloc(Nc * sizeof(char *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(k=0; k < Nc; k++) {
	    if((((*string2ptr)[j][k]) = (char *) malloc(MAXLEN)) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	}
	break;
      case VARTOOLS_TYPE_INT:
	int2ptr = (int ***) s->dataptr;
	if(((*int2ptr) = (int **) malloc(Nthreads * sizeof(int *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*int2ptr)[j]) = (int *) malloc(Nc * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_SHORT:
	short2ptr = (short ***) s->dataptr;
	if(((*short2ptr) = (short **) malloc(Nthreads * sizeof(short *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*short2ptr)[j]) = (short *) malloc(Nc * sizeof(short))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_FLOAT:
	float2ptr = (float ***) s->dataptr;
	if(((*float2ptr) = (float **) malloc(Nthreads * sizeof(float *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*float2ptr)[j]) = (float *) malloc(Nc * sizeof(float))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_LONG:
	long2ptr = (long ***) s->dataptr;
	if(((*long2ptr) = (long **) malloc(Nthreads * sizeof(long *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*long2ptr)[j]) = (long *) malloc(Nc * sizeof(long))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      case VARTOOLS_TYPE_CHAR:
	char2ptr = (char ***) s->dataptr;
	if(((*char2ptr) = (char **) malloc(Nthreads * sizeof(char *))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0; j < Nthreads; j++) {
	  if((((*char2ptr)[j]) = (char *) malloc(Nc)) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	break;
      default:
	vt_error(ERR_BADTYPE);
      }
    }
  }
}

int CountColumnsInLine(char *line)
{
  int j, i;
  j = 0;
  i = 0;
  while(line[j] != '\0' && line[j] != '\n') {
    while((line[j] == ' ' || line[j] == '\t') && 
	  line[j] != '\0' && line[j] != '\n') j++;
    if(line[j] != '\0' && line[j] != '\n') i++;
    while(line[j] != ' ' && line[j] != '\t' && 
	  line[j] != '\0' && line[j] != '\n') j++;
  }
  return(i);
}


int GetNextColStringLength(char *line)
{
  int j;
  j = 0;
  while((line[j] == ' ' || line[j] == '\t') && 
	line[j] != '\0' && line[j] != '\n') j++;
  if(line[j] == '\0' || line[j] == '\n') return 0;
  while(line[j] != ' ' && line[j] != '\t' && 
	line[j] != '\0' && line[j] != '\n') j++;
  return(j);
}


void InitCommands(ProgramData *p, Command *c)
{

  int i, j, k, ii, jj, kk, Nlcs, Ncommands;
  FILE *inlist;
  char **inputlistlines, *teststring;
  char **inputlistlines_tmp;
  size_t *size_inputlistline;
  size_t *size_inputlistline_tmp;

  int Nkillharmterms;
  int sizeperptrs;
  int *Npers;
  double ***perptrs;
  int sizeinputlistvec = 1000;
  int sizeinputlistvec_tmp = 1000;
  double *dblptr;
  float *fltptr;
  int *intptr;
  char *charptr;
  char **stringptr;
  long *longptr;
  short *shortptr;

#ifdef PARALLEL
  pthread_mutexattr_t mutex_init;
#endif

  Ncommands = p->Ncommands;

  /* Read in the light curve list.  allocate memory for all the various arrays within the commands. The amount of memory to allocate depends on whether or not we're reading in all the light curves. */

  if(p->listflag && !p->headeronly && !p->inputlistformat &&
     !p->showinputlcformat)
    {
      if(!p->readfromstdinflag)
	{
	  if((inlist = fopen(p->lclistname,"r")) == NULL)
	    vt_error2(ERR_FILENOTFOUND,p->lclistname);
	}
      else
	inlist = stdin;

      if(!p->inlist_lcnames_from_allcolumns) {
	/* Read the file first into a buffer */
	if((inputlistlines = (char **) malloc(sizeinputlistvec * sizeof(char *))) == NULL ||
	   (size_inputlistline = (size_t *) malloc(sizeinputlistvec * sizeof(size_t))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0;j<sizeinputlistvec;j++) {
	  size_inputlistline[j] = MAXLEN;
	  if((inputlistlines[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	
	p->Nlcs = 0;

	while(gnu_getline(&(inputlistlines[p->Nlcs]), &(size_inputlistline[p->Nlcs]), inlist) >= 0)
	  {
	    if(inputlistlines[p->Nlcs][0] != '#')
	      p->Nlcs++;
	    /* Increase the size of the buffer if we need more space for the next line */
	    if(p->Nlcs >= sizeinputlistvec)
	      {
		sizeinputlistvec += 1000;
		if((inputlistlines = (char **) realloc(inputlistlines, sizeinputlistvec * sizeof(char *))) == NULL ||
		   (size_inputlistline = (size_t *) realloc(size_inputlistline, sizeinputlistvec * sizeof(size_t))) == NULL)
		  vt_error(ERR_MEMALLOC);
		for(j=sizeinputlistvec - 1000; j < sizeinputlistvec; j++)
		  {
		    size_inputlistline[j] = MAXLEN;
		    if((inputlistlines[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
		      vt_error(ERR_MEMALLOC);
		  }
	      }
	  }
      } else {
	sizeinputlistvec = 0;
	/* Recast all columns in each input line into a single list of files */
	if((inputlistlines_tmp = (char **) malloc(sizeinputlistvec_tmp * sizeof(char *))) == NULL ||
	   (size_inputlistline_tmp = (size_t *) malloc(sizeinputlistvec_tmp * sizeof(size_t))) == NULL)
	  vt_error(ERR_MEMALLOC);
	for(j=0;j<sizeinputlistvec_tmp;j++) {
	  size_inputlistline_tmp[j] = MAXLEN;
	  if((inputlistlines_tmp[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
	    vt_error(ERR_MEMALLOC);
	}
	
	i = 0;
	while(gnu_getline(&(inputlistlines_tmp[i]), &(size_inputlistline_tmp[i]), inlist) >= 0)
	  {
	    if(inputlistlines_tmp[i][0] != '#')
	      i++;
	    /* Increase the size of the buffer if we need more space for the next line */
	    if(i >= sizeinputlistvec_tmp)
	      {
		sizeinputlistvec_tmp += 1000;
		if((inputlistlines_tmp = (char **) realloc(inputlistlines_tmp, sizeinputlistvec_tmp * sizeof(char *))) == NULL ||
		   (size_inputlistline_tmp = (size_t *) realloc(size_inputlistline_tmp, sizeinputlistvec_tmp * sizeof(size_t))) == NULL)
		  vt_error(ERR_MEMALLOC);
		for(j=sizeinputlistvec_tmp - 1000; j < sizeinputlistvec_tmp; j++)
		  {
		    size_inputlistline_tmp[j] = MAXLEN;
		    if((inputlistlines_tmp[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
		      vt_error(ERR_MEMALLOC);
		  }
	      }
	  }
	
	p->Nlcs = 0;
	
	for(j = 0; j < i; j++) {
	  /* Parse all the columns and copy them into new lines */
	  k = CountColumnsInLine(inputlistlines_tmp[j]);

	  if(p->Nlcs +k >= sizeinputlistvec)
	    {
	      if(!sizeinputlistvec) {
		sizeinputlistvec = p->Nlcs + k;
		if((inputlistlines = (char **) malloc(sizeinputlistvec * sizeof(char *))) == NULL ||
		   (size_inputlistline = (size_t *) malloc(sizeinputlistvec * sizeof(size_t))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      } else {
		sizeinputlistvec = p->Nlcs + k;
		if((inputlistlines = (char **) realloc(inputlistlines, sizeinputlistvec * sizeof(char *))) == NULL ||
		   (size_inputlistline = (size_t *) realloc(size_inputlistline, sizeinputlistvec * sizeof(size_t))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	    }
	  jj = 0;
	  for(ii = 0; ii < k; ii++) {
	    kk = GetNextColStringLength(&(inputlistlines_tmp[j][jj]));
	    if((inputlistlines[p->Nlcs] = (char *) malloc((kk+1)*sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    size_inputlistline[p->Nlcs] = kk+1;
	    jj += parseone(&(inputlistlines_tmp[j][jj]),(void *) ((inputlistlines[p->Nlcs])), VARTOOLS_TYPE_STRING);
	    p->Nlcs += 1;
	  }
	}
	for(j=0; j < sizeinputlistvec_tmp; j++) {
	  free(inputlistlines_tmp[j]);
	}
	free(inputlistlines_tmp);
	free(size_inputlistline_tmp);
      }
      Nlcs = p->Nlcs;
    }
  else {
    p->Nlcs = 1;
    Nlcs = 1;
  }

  if(p->Ncopycommands > 0) {
    p->Nlcs = p->Nlcs * p->Ncopiestotal;
    Nlcs = p->Nlcs;
    if(p->fileflag) {
      if((p->lcnames = (char **) realloc(p->lcnames,Nlcs * sizeof(char *))) == NULL ||
	 (p->NJD = (int *) realloc(p->NJD,Nlcs * sizeof(int))) == NULL ||
	 (p->is_inputlc_fits = (int *) realloc(p->is_inputlc_fits,Nlcs * sizeof(int))) == NULL ||
	 (p->skipfaillc = (int *) realloc(p->skipfaillc,Nlcs * sizeof(int))) == NULL)
	vt_error(ERR_MEMALLOC);
      for(j=1; j < p->Nlcs; j++) {
	p->is_inputlc_fits[j] = 0;
	p->skipfaillc[j] = 0;
	if((p->lcnames[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
	  vt_error(ERR_MEMALLOC);
      }
    }
  }

  /* Determine the input lc columns */
  DetermineColumns(p, c);

  /* Prepare the output columns, and link them to command inputs if needed */
  p->Ncolumns = 0;
  CreateOutputColumns(p, c, p->Ncommands);
  linkcolumns(p);


 /* Compile any analytic expressions which will need to be evaluated */
  CompileAllExpressions(p, c);

  /* Allocate memory for the data to be read in from the input list */
  MemAllocDataFromInputList(p, p->Nlcs);

    /* Parse the input list */
  if(p->listflag && !p->headeronly && !p->inputlistformat &&
     !p->showinputlcformat)
    {
      ParseInputList(p, inputlistlines, Nlcs);

      if(inlist != stdin)
	fclose(inlist);

      for(i=0; i < sizeinputlistvec; i++)
	free(inputlistlines[i]);
      free(inputlistlines);
      free(size_inputlistline);
    }
  else if(!p->listflag && p->NDataFromInputList > 0)
    EvaluateInputListVariables(p, Nlcs);

  if(p->Ncopycommands > 0)
    SetupLCCopies(p, c);

#ifdef PARALLEL
  /* Prepare the thread data */
  /*  if(p->Nproc_allow > 1) {*/
    if((p->threadsinuse = (int *) malloc(p->Nproc_allow * sizeof(int))) == NULL ||
       (p->pth = (pthread_t *) malloc(p->Nproc_allow * sizeof(pthread_t))) == NULL ||
       (p->pth_init = (char *) malloc(p->Nproc_allow * sizeof(char))) == NULL)
      vt_error(ERR_MEMALLOC);
    for(i=0; i < p->Nproc_allow; i++)
      p->threadsinuse[i] = 0;

    pthread_mutexattr_init(&mutex_init);

    pthread_mutexattr_settype(&mutex_init, PTHREAD_MUTEX_ERRORCHECK);

    pthread_mutex_init(&(p->Nproc_mutex),&mutex_init);
    pthread_mutex_init(&(p->outfile_mutex),&mutex_init);
    pthread_mutex_init(&(p->cfitsio_mutex),&mutex_init);
    pthread_mutex_init(&(p->is_lc_ready_mutex),&mutex_init);
    pthread_mutex_init(&(p->lc_getcolumnsfromheader_mutex),&mutex_init);
    pthread_mutex_init(&(p->cspice_mutex),&mutex_init);
    /*  }*/
#endif

  /* If we're reading all the light curves take Nlcs = the real number of light curves, otherwise set it equal to 1 or to the number of threads. Then allocate the memory. */
  if(p->readallflag && !p->headeronly && !p->inputlistformat &&
     !p->showinputlcformat)
    Nlcs = p->Nlcs;
  else
    {
#ifdef PARALLEL
      Nlcs = p->Nproc_allow;
#else
      Nlcs = 1;
#endif
    }

  MemAllocScalarData(p, Nlcs);

  if((p->sizesinglelc = (int *) malloc(Nlcs * sizeof(int))) == NULL)
    vt_error(ERR_MEMALLOC);

  for(i=0; i < Nlcs; i++)
    p->sizesinglelc[i] = 0;

  if(p->isifcommands) {
    if((p->IfStack = (_IfStack **) malloc(Nlcs * sizeof(_IfStack *))) == NULL)
      vt_error(ERR_MEMALLOC);
    for(i=0; i < Nlcs; i++) {
      p->IfStack[i] = CreateIfStack();
    }
  }

  if(p->NJD == NULL) {
    if((p->NJD = (int *) malloc(Nlcs * sizeof(int))) == NULL)
      vt_error(ERR_MEMALLOC);
  }
  if(p->fits_header_adds == NULL) {
    if((p->fits_header_adds = (_vartools_outlcfits_header_additions *) malloc(Nlcs * sizeof(_vartools_outlcfits_header_additions))) == NULL)
      vt_error(ERR_MEMALLOC);
    for(i = 0; i < Nlcs; i++) {
      p->fits_header_adds[i].N_added_keywords = 0;
      p->fits_header_adds[i].size_added_keywords_vec = 0;
      p->fits_header_adds[i].hdrterms = NULL;
      p->fits_header_adds[i].N_deleted_keywords = 0;
      p->fits_header_adds[i].size_deleted_keywords_vec = 0;
      p->fits_header_adds[i].delterms = NULL;
      p->fits_header_adds[i].N_header_ops = 0;
    }
  } else if(p->Ncopycommands > 0 && Nlcs > 1 && p->fileflag) {
    if((p->fits_header_adds = (_vartools_outlcfits_header_additions *) realloc(p->fits_header_adds,Nlcs * sizeof(_vartools_outlcfits_header_additions))) == NULL)
      vt_error(ERR_MEMALLOC);
    for(j=1; j < Nlcs; j++) {
      p->fits_header_adds[j].N_added_keywords = 0;
      p->fits_header_adds[j].size_added_keywords_vec = 0;
      p->fits_header_adds[j].hdrterms = NULL;
      p->fits_header_adds[j].N_deleted_keywords = 0;
      p->fits_header_adds[j].size_deleted_keywords_vec = 0;
      p->fits_header_adds[j].delterms = NULL;
      p->fits_header_adds[j].N_header_ops = 0;
    }
  }

  for(i=0;i<Ncommands;i++)
    {
      switch(c[i].cnum)
	{
#ifdef DYNAMICLIB
	case CNUM_USERCOMMAND:
	  MemAllocDataForUserCommand(&(c[i]), Nlcs);
	  break;
#endif
	case CNUM_CLIP:
	  if((c[i].Clip->Nclip = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_EXPRESSION:
	  /* Per-LC scratch buffer for the optional 'outputcolumn'
	     keyword.  Only allocated when the keyword was given (parser
	     sets ExpressionCommand->outputcolumn=1).  RunExpressionCommand
	     writes the freshly-computed value here per LC, and outcolumns.c
	     registers it as an addcolumn() data pointer. */
	  if(c[i].ExpressionCommand->outputcolumn) {
	    if((c[i].ExpressionCommand->outputcolumn_buffer =
		(double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  break;
	case CNUM_ENSEMBLERESCALESIG:
	  if((c[i].Ensemblerescalesig->rescalefactor = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ensemblerescalesig->chi2_old = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ensemblerescalesig->chi2_new = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_RESCALESIG:
	  if((c[i].Rescalesig->rescalefactor = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Rescalesig->chi2_old = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Rescalesig->chi2_new = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_COPYLC:
	  if((c[i].CopyLC->SaveListData->lclistindx = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->runyet = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Ndblterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Nsterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Nshterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Nlterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Niterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Nfterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->Ncterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->SaveListData->dblterms = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].CopyLC->SaveListData->sterms = (char **) malloc(Nlcs * sizeof(char *))) == NULL ||
	     (c[i].CopyLC->SaveListData->iterms = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].CopyLC->SaveListData->lterms = (long **) malloc(Nlcs * sizeof(long *))) == NULL ||
	     (c[i].CopyLC->SaveListData->shterms = (short **) malloc(Nlcs * sizeof(short *))) == NULL ||
	     (c[i].CopyLC->SaveListData->fterms = (float **) malloc(Nlcs * sizeof(float *))) == NULL ||
	     (c[i].CopyLC->SaveListData->cterms = (char **) malloc(Nlcs * sizeof(char *))) == NULL ||
	     (c[i].CopyLC->sizearray_IfStruct_wasfoundtrue_copy = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].CopyLC->IfStruct_wasfoundtrue_copy = (char **) malloc(Nlcs * sizeof(char *))) == NULL ||
	     (c[i].CopyLC->IfStack = (_IfStack **) malloc(Nlcs * sizeof(_IfStack *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      c[i].CopyLC->sizearray_IfStruct_wasfoundtrue_copy[j] = 0;
	      c[i].CopyLC->IfStack[j] = NULL;
	      c[i].CopyLC->SaveListData->runyet[j] = 0;
	    }
	  /* Note that the copylc command has an associated savelc command
             so we can use the same initialization code for its SaveLC 
             structure, hence no break. */
	case CNUM_SAVELC:
	  if((c[i].Savelc->NJD = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->lclistindx = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->dblterms = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	     (c[i].Savelc->sterms = (char ***) malloc(Nlcs * sizeof(char ***))) == NULL ||
	     (c[i].Savelc->iterms = (int ***) malloc(Nlcs * sizeof(int ***))) == NULL ||
	     (c[i].Savelc->lterms = (long ***) malloc(Nlcs * sizeof(long ***))) == NULL ||
	     (c[i].Savelc->shterms = (short ***) malloc(Nlcs * sizeof(short ***))) == NULL ||
	     (c[i].Savelc->fterms = (float ***) malloc(Nlcs * sizeof(float ***))) == NULL ||
	     (c[i].Savelc->cterms = (char ***) malloc(Nlcs * sizeof(char ***))) == NULL ||
	     (c[i].Savelc->Nshterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Nlterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Niterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Nfterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Ncterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->stringid_idx = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Savelc->sizestringid_idxvecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
             (c[i].Savelc->sizevecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
             (c[i].Savelc->sizesvecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Ndblterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->Nsterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Savelc->runyet = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      c[i].Savelc->runyet[j] = 0;
	      c[i].Savelc->sizevecs[j] = 0;
	      c[i].Savelc->sizesvecs[j] = 0;
	      c[i].Savelc->dblterms[j] = NULL;
	      c[i].Savelc->sterms[j] = NULL;
	      c[i].Savelc->stringid_idx[j] = NULL;
	      c[i].Savelc->iterms[j] = NULL;
	      c[i].Savelc->lterms[j] = NULL;
	      c[i].Savelc->shterms[j] = NULL;
	      c[i].Savelc->fterms[j] = NULL;
	      c[i].Savelc->cterms[j] = NULL;
	    }
	  break;
	case CNUM_RESTRICTTIMES:
	  if(c[i].RestrictTimes->restricttype == VARTOOLS_RESTRICTTIMES_JDRANGE) {
	    if(c[i].RestrictTimes->minJDtype != PERTYPE_SPECIFIED){
	      if((c[i].RestrictTimes->minJD = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	    if(c[i].RestrictTimes->maxJDtype != PERTYPE_SPECIFIED){
	      if((c[i].RestrictTimes->maxJD = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  }
	  if(c[i].RestrictTimes->saveexcludedpoints) {
	    if((c[i].RestrictTimes->s = (_Savelc *) malloc(sizeof(_Savelc))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if((c[i].RestrictTimes->s->NJD = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->lclistindx = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->dblterms = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	       (c[i].RestrictTimes->s->sterms = (char ***) malloc(Nlcs * sizeof(char ***))) == NULL ||
	       (c[i].RestrictTimes->s->iterms = (int ***) malloc(Nlcs * sizeof(int ***))) == NULL ||
	       (c[i].RestrictTimes->s->lterms = (long ***) malloc(Nlcs * sizeof(long ***))) == NULL ||
	       (c[i].RestrictTimes->s->shterms = (short ***) malloc(Nlcs * sizeof(short ***))) == NULL ||
	       (c[i].RestrictTimes->s->fterms = (float ***) malloc(Nlcs * sizeof(float ***))) == NULL ||
	       (c[i].RestrictTimes->s->cterms = (char ***) malloc(Nlcs * sizeof(char ***))) == NULL ||
	       (c[i].RestrictTimes->s->Nshterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Nlterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Niterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Nfterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Ncterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->stringid_idx = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	       (c[i].RestrictTimes->s->sizestringid_idxvecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->sizevecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->sizesvecs = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Ndblterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->Nsterms = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].RestrictTimes->s->runyet = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++)
	      {
		c[i].RestrictTimes->s->runyet[j] = 0;
		c[i].RestrictTimes->s->sizevecs[j] = 0;
		c[i].RestrictTimes->s->sizesvecs[j] = 0;
		c[i].RestrictTimes->s->dblterms[j] = NULL;
		c[i].RestrictTimes->s->sterms[j] = NULL;
		c[i].RestrictTimes->s->stringid_idx[j] = NULL;
		c[i].RestrictTimes->s->iterms[j] = NULL;
		c[i].RestrictTimes->s->lterms[j] = NULL;
		c[i].RestrictTimes->s->shterms[j] = NULL;
		c[i].RestrictTimes->s->fterms[j] = NULL;
		c[i].RestrictTimes->s->cterms[j] = NULL;
	      }
	  }
	  break;
        case CNUM_CHI2_NOBIN:
	  if((c[i].Chi2_NoBin->chi2val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Chi2_NoBin->wtave = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_CHI2_BIN:
	  if((c[i].Chi2_Bin->chi2binvals = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Chi2_Bin->wtavebin = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Chi2_Bin->chi2binvals[j] = (double *) malloc(c[i].Chi2_Bin->Nbin * sizeof(double))) == NULL ||
	       (c[i].Chi2_Bin->wtavebin[j] = (double *) malloc(c[i].Chi2_Bin->Nbin * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_CHANGEERROR:
	  if((c[i].Changeerror->rmsval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Changeerror->ave = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Changeerror->ngood = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_RMS_NOBIN:
	  if((c[i].RMS_NoBin->rmsval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].RMS_NoBin->ave = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].RMS_NoBin->rmsthy = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].RMS_NoBin->ngood = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_RMS_BIN:
	  if((c[i].RMS_Bin->rmsbinvals = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].RMS_Bin->rmsthybin = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].RMS_Bin->rmsbinvals[j] = (double *) malloc(c[i].RMS_Bin->Nbin * sizeof(double))) == NULL ||
	       (c[i].RMS_Bin->rmsthybin[j] = (double *) malloc(c[i].RMS_Bin->Nbin * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_JSTET:
	  if((c[i].Jstet->jst = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Jstet->kur = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Jstet->lst = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_ALARM:
	  if((c[i].Alarm->alarmvals = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_VONNEUMANN:
	  if((c[i].VonNeumann->etavals = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_PERCENTILERATIOS:
	  if((c[i].Percentileratios->medmeddev_over_stddev = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Percentileratios->amp = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Percentileratios->asym = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++) {
	    if((c[i].Percentileratios->amp[j] = (double *) malloc(c[i].Percentileratios->Npairs * sizeof(double))) == NULL ||
	       (c[i].Percentileratios->asym[j] = (double *) malloc(c[i].Percentileratios->Npairs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  break;
	case CNUM_BEYONDNSIGMA:
	  if((c[i].BeyondNsigma->frac_above = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BeyondNsigma->frac_below = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++) {
	    if((c[i].BeyondNsigma->frac_above[j] = (double *) malloc(c[i].BeyondNsigma->NN * sizeof(double))) == NULL ||
	       (c[i].BeyondNsigma->frac_below[j] = (double *) malloc(c[i].BeyondNsigma->NN * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  break;
	case CNUM_SLOPESTATS:
	  if((c[i].Slopestats->median_abs_dmdt = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Slopestats->max_abs_dmdt    = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Slopestats->mad_dmdt        = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Slopestats->frac_above      = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Slopestats->frac_below      = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++) {
	    if((c[i].Slopestats->median_abs_dmdt[j] = (double *) malloc(c[i].Slopestats->N_bin * sizeof(double))) == NULL ||
	       (c[i].Slopestats->max_abs_dmdt[j]    = (double *) malloc(c[i].Slopestats->N_bin * sizeof(double))) == NULL ||
	       (c[i].Slopestats->mad_dmdt[j]        = (double *) malloc(c[i].Slopestats->N_bin * sizeof(double))) == NULL ||
	       (c[i].Slopestats->frac_above[j]      = (double *) malloc(c[i].Slopestats->N_bin * c[i].Slopestats->N_thresh * sizeof(double))) == NULL ||
	       (c[i].Slopestats->frac_below[j]      = (double *) malloc(c[i].Slopestats->N_bin * c[i].Slopestats->N_thresh * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  break;
	case CNUM_CODYM:
	  if((c[i].CodyM->M       = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyM->d10     = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyM->dmed    = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyM->sigma_d = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyM->Npoints = (int *)    malloc(Nlcs * sizeof(int)))    == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_RUNLENGTH:
	  if((c[i].Runlength->above_maxlen    = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->above_nruns     = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->above_meanlen   = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->below_maxlen    = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->below_nruns     = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->below_meanlen   = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->outhigh_maxlen  = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->outhigh_nruns   = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->outhigh_meanlen = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->outlow_maxlen   = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->outlow_nruns    = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	     (c[i].Runlength->outlow_meanlen  = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->medval          = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->madval          = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Runlength->kval            = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_CODYQ:
	  /* period[Nlcs][1]: list-sourced periods are populated by
	     RegisterDataFromInputList; for any other pertype we allocate
	     here and fill the value in processcommand. */
	  if(c[i].CodyQ->pertype != PERTYPE_SPECIFIED) {
	    if((c[i].CodyQ->period = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j = 0; j < Nlcs; j++)
	      if((c[i].CodyQ->period[j] = (double *) malloc(sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	  }
	  if((c[i].CodyQ->Q         = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyQ->RMS_raw   = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyQ->RMS_resid = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyQ->Sigma     = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].CodyQ->Npoints   = (int *)    malloc(Nlcs * sizeof(int)))    == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_STRUCTUREFUNCTION:
	  if(c[i].StructureFunction->do_fit_drw) {
	    if((c[i].StructureFunction->sigma_long = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].StructureFunction->tau        = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].StructureFunction->chi2       = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].StructureFunction->dof        = (int *)    malloc(Nlcs * sizeof(int)))    == NULL ||
	       (c[i].StructureFunction->converged  = (int *)    malloc(Nlcs * sizeof(int)))    == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  if(c[i].StructureFunction->do_report_in_table) {
	    int ne = c[i].StructureFunction->n_report_edges;
	    if((c[i].StructureFunction->report_dt       = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].StructureFunction->report_sf       = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].StructureFunction->report_sigma_sf = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].StructureFunction->report_npairs   = (int **)    malloc(Nlcs * sizeof(int *)))    == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j = 0; j < Nlcs; j++) {
	      if((c[i].StructureFunction->report_dt[j]       = (double *) malloc(ne * sizeof(double))) == NULL ||
	         (c[i].StructureFunction->report_sf[j]       = (double *) malloc(ne * sizeof(double))) == NULL ||
	         (c[i].StructureFunction->report_sigma_sf[j] = (double *) malloc(ne * sizeof(double))) == NULL ||
	         (c[i].StructureFunction->report_npairs[j]   = (int *)    malloc(ne * sizeof(int)))    == NULL)
	        vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;
	case CNUM_DRWFIT:
	  if((c[i].DRWFit->sigma_long = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->tau        = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->mu         = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->lnL        = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->dlnL_noise = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->dlnL_inf   = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].DRWFit->converged  = (int *)    malloc(Nlcs * sizeof(int)))    == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_AOV:
	  if((c[i].Aov->aveaov = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->rmsaov = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->aveaov_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Aov->rmsaov_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Aov->peakperiods = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Aov->peakvalues = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Aov->peakSNR = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Aov->minp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->maxp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->subsample_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->finetune_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Aov->Nbin_vals = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Aov->peakFAP = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Aov->peakperiods[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Aov->peakvalues[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Aov->peakSNR[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Aov->peakFAP[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Aov->aveaov_whiten[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Aov->rmsaov_whiten[j] = (double *) malloc(c[i].Aov->Npeaks * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  if(c[i].Aov->fixperiodSNR)
	    {
	      if((c[i].Aov->fixperiodSNR_peakvalues = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].Aov->fixperiodSNR_peakSNR = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].Aov->fixperiodSNR_peakFAP = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      if(c[i].Aov->fixperiodSNR_pertype != PERTYPE_SPECIFIED)
		{
		  if((c[i].Aov->fixperiodSNR_periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  for(j=0;j<Nlcs;j++)
		    {
		      if((c[i].Aov->fixperiodSNR_periods[j] = (double *) malloc(sizeof(double))) == NULL)
			vt_error(ERR_MEMALLOC);
		    }
		}
	    }
	  break;
	case CNUM_PDM:
	  if((c[i].Pdm->peakperiods   = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Pdm->peakvalues    = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Pdm->peakSNR       = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Pdm->peakFAP       = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Pdm->avetheta      = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->rmstheta      = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->minp_vals     = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->maxp_vals     = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->subsample_vals= (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->finetune_vals = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Pdm->Nbin_vals     = (int *)     malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Pdm->Nc_vals       = (int *)     malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Pdm->dphi_vals     = (double *)  malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Pdm->peakperiods[j] = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Pdm->peakvalues[j]  = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Pdm->peakSNR[j]     = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Pdm->peakFAP[j]     = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  if(c[i].Pdm->whiten) {
	    if((c[i].Pdm->avetheta_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Pdm->rmstheta_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++)
	      if((c[i].Pdm->avetheta_whiten[j] = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL ||
		 (c[i].Pdm->rmstheta_whiten[j] = (double *) malloc(c[i].Pdm->Npeaks * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	  }
	  if(c[i].Pdm->fixperiodSNR) {
	    if((c[i].Pdm->fixperiodSNR_peakvalues = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Pdm->fixperiodSNR_peakSNR    = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Pdm->fixperiodSNR_peakFAP    = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if(c[i].Pdm->fixperiodSNR_pertype != PERTYPE_SPECIFIED) {
	      if((c[i].Pdm->fixperiodSNR_periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Pdm->fixperiodSNR_periods[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;

	case CNUM_FTP:
	  if((c[i].Ftp->peakperiods    = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ftp->peakvalues     = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ftp->peakSNR        = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ftp->peakNegAmp     = (int **)    malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Ftp->peakTheta      = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ftp->avepower       = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ftp->rmspower       = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ftp->minp_vals      = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ftp->maxp_vals      = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ftp->subsample_vals = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ftp->finetune_vals  = (double *)  malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Ftp->peakperiods[j] = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Ftp->peakvalues[j]  = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Ftp->peakSNR[j]     = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL ||
	       (c[i].Ftp->peakNegAmp[j]  = (int *)    malloc(c[i].Ftp->Npeaks * sizeof(int))) == NULL ||
	       (c[i].Ftp->peakTheta[j]   = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  if(c[i].Ftp->whiten) {
	    if((c[i].Ftp->avepower_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Ftp->rmspower_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++)
	      if((c[i].Ftp->avepower_whiten[j] = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL ||
		 (c[i].Ftp->rmspower_whiten[j] = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	  }
	  if(c[i].Ftp->fixperiodSNR) {
	    if((c[i].Ftp->fixperiodSNR_peakvalues = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Ftp->fixperiodSNR_peakSNR    = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Ftp->fixperiodSNR_peakNegAmp = (int *)    malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].Ftp->fixperiodSNR_peakTheta  = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if(c[i].Ftp->fixperiodSNR_pertype != PERTYPE_SPECIFIED) {
	      if((c[i].Ftp->fixperiodSNR_periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Ftp->fixperiodSNR_periods[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	    if((c[i].Ftp->fixperiodSNR_peakFAP = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  if((c[i].Ftp->peakFAP = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Ftp->peakFAP[j] = (double *) malloc(c[i].Ftp->Npeaks * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  break;

	case CNUM_MATCHEDFILTER:
	  {
	    _MatchedFilter *mf = c[i].MatchedFilter;
	    int pk;
	    if((mf->peaktimes = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (mf->peakSNR   = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (mf->peakamps  = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (mf->mean_snr  = (double *)  malloc(Nlcs * sizeof(double))) == NULL ||
	       (mf->rms_snr   = (double *)  malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++)
	      if((mf->peaktimes[j] = (double *) malloc(mf->Npeaks * sizeof(double))) == NULL ||
		 (mf->peakSNR[j]   = (double *) malloc(mf->Npeaks * sizeof(double))) == NULL ||
		 (mf->peakamps[j]  = (double *) malloc(mf->Npeaks * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    /* Per-LC scalar arrays for var/expr-sourced parameters. */
	    for(pk=0; pk<mf->nparams; pk++)
	      if((mf->p[pk].vals = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    if((mf->support.vals = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if(mf->min_sep_given) {
	      if((mf->min_sep.vals = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;

	case CNUM_HARMAOV:
	  if((c[i].AovHarm->aveaov = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->rmsaov = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->aveaov_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->rmsaov_whiten = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->peakperiods = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->peakvalues = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->peakSNR = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->peakFAP = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].AovHarm->minp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->maxp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->subsample_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->finetune_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].AovHarm->Nharm_vals = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].AovHarm->peakNharm = (int **) malloc(Nlcs * sizeof(int *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].AovHarm->peakperiods[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->peakvalues[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->aveaov_whiten[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->rmsaov_whiten[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->peakSNR[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->peakFAP[j] = (double *) malloc(c[i].AovHarm->Npeaks * sizeof(double))) == NULL ||
	       (c[i].AovHarm->peakNharm[j] = (int *) malloc(c[i].AovHarm->Npeaks * sizeof(int))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  if(c[i].AovHarm->fixperiodSNR)
	    {
	      if((c[i].AovHarm->fixperiodSNR_peakvalues = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].AovHarm->fixperiodSNR_peakSNR = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].AovHarm->fixperiodSNR_peakFAP = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      if(c[i].AovHarm->fixperiodSNR_pertype != PERTYPE_SPECIFIED)
		{
		  if((c[i].AovHarm->fixperiodSNR_periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  for(j=0;j<Nlcs;j++)
		    {
		      if((c[i].AovHarm->fixperiodSNR_periods[j] = (double *) malloc(sizeof(double))) == NULL)
			vt_error(ERR_MEMALLOC);
		    }
		}
	    }
	  break;
	case CNUM_LS:
	  if((c[i].Ls->peakperiods = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ls->peakvalues = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ls->peakFAP = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Ls->minp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ls->maxp_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ls->subsample_vals = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Ls->SNRvalues = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].Ls->peakperiods[j] = (double *) calloc(c[i].Ls->Npeaks, sizeof(double))) == NULL ||
	       (c[i].Ls->peakvalues[j] = (double *) calloc(c[i].Ls->Npeaks, sizeof(double))) == NULL ||
	       (c[i].Ls->peakFAP[j] = (double *) calloc(c[i].Ls->Npeaks, sizeof(double))) == NULL ||
	       (c[i].Ls->SNRvalues[j] = (double *) calloc(c[i].Ls->Npeaks, sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  if(c[i].Ls->fixperiodSNR)
	    {
	      if((c[i].Ls->fixperiodSNR_peakvalues = (double *) calloc(Nlcs, sizeof(double))) == NULL ||
		 (c[i].Ls->fixperiodSNR_SNRvalues = (double *) calloc(Nlcs, sizeof(double))) == NULL ||
		 (c[i].Ls->fixperiodSNR_FAPvalues = (double *) calloc(Nlcs, sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      if(c[i].Ls->fixperiodSNR_pertype != PERTYPE_SPECIFIED)
		{
		  if((c[i].Ls->fixperiodSNR_periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  for(j=0;j<Nlcs;j++)
		    {
		      if((c[i].Ls->fixperiodSNR_periods[j] = (double *) calloc(1, sizeof(double))) == NULL)
			vt_error(ERR_MEMALLOC);
		    }
		}
	    }
	  break;
	case CNUM_DECORR:
	  if((c[i].Decorr->b = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Decorr->b_err = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Decorr->chi2val = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if(c[i].Decorr->N_decorrterms_total > 0)
	      if((c[i].Decorr->b[j] = (double *) malloc(c[i].Decorr->N_decorrterms_total * sizeof(double))) == NULL ||
		 (c[i].Decorr->b_err[j] = (double *) malloc(c[i].Decorr->N_decorrterms_total * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_GETLSAMPTHRESH:
	  if(c[i].GetLSAmpThresh->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].GetLSAmpThresh->period = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].GetLSAmpThresh->period[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  if((c[i].GetLSAmpThresh->ampthresh_scale = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].GetLSAmpThresh->amp = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_KILLHARM:
	  if(c[i].Killharm->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].Killharm->periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Killharm->periods[j] = (double *) malloc(c[i].Killharm->Nper * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  if((c[i].Killharm->subharmA = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	     (c[i].Killharm->subharmB = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	     (c[i].Killharm->harmA = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	     (c[i].Killharm->harmB = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	     (c[i].Killharm->fundA = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Killharm->fundB = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Killharm->mean = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Killharm->amp = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      if((c[i].Killharm->subharmA[j] = (double **) malloc(c[i].Killharm->Nper * sizeof(double *))) == NULL ||
		 (c[i].Killharm->subharmB[j] = (double **) malloc(c[i].Killharm->Nper * sizeof(double *))) == NULL ||
		 (c[i].Killharm->harmA[j] = (double **) malloc(c[i].Killharm->Nper * sizeof(double *))) == NULL ||
		 (c[i].Killharm->harmB[j] = (double **) malloc(c[i].Killharm->Nper * sizeof(double *))) == NULL ||
		 (c[i].Killharm->fundA[j] = (double *) malloc(c[i].Killharm->Nper * sizeof(double))) == NULL ||
		 (c[i].Killharm->fundB[j] = (double *) malloc(c[i].Killharm->Nper * sizeof(double))) == NULL ||
		 (c[i].Killharm->amp[j] = (double *) malloc(c[i].Killharm->Nper * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(k=0;k<c[i].Killharm->Nper;k++)
		if((c[i].Killharm->subharmA[j][k] = (double *) malloc(c[i].Killharm->Nsubharm * sizeof(double))) == NULL ||
		   (c[i].Killharm->subharmB[j][k] = (double *) malloc(c[i].Killharm->Nsubharm * sizeof(double))) == NULL ||
		   (c[i].Killharm->harmA[j][k] = (double *) malloc(c[i].Killharm->Nharm * sizeof(double))) == NULL ||
		   (c[i].Killharm->harmB[j][k] = (double *) malloc(c[i].Killharm->Nharm * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
		}
	  break;
	case CNUM_FOURIERFILTER:
	  if((c[i].FourierFilter->mean_mag  = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].FourierFilter->rms_in    = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].FourierFilter->rms_out   = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].FourierFilter->nfreqcalc = (int *)    malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].FourierFilter->nfreqfilt = (int *)    malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_INJECTHARM:
	  if(c[i].Injectharm->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].Injectharm->periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Injectharm->periods[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  if((c[i].Injectharm->periodinject = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Injectharm->harm_amp = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Injectharm->harm_phase = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Injectharm->subharm_amp = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Injectharm->subharm_phase = (double **) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      if((c[i].Injectharm->harm_amp[j] = (double *) malloc((c[i].Injectharm->Nharm + 1) * sizeof(double))) == NULL ||
		 (c[i].Injectharm->harm_phase[j] = (double *) malloc((c[i].Injectharm->Nharm + 1) * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      if(c[i].Injectharm->Nsubharm > 0)
		{
		  if((c[i].Injectharm->subharm_amp[j] = (double *) malloc((c[i].Injectharm->Nsubharm) * sizeof(double))) == NULL ||
		     (c[i].Injectharm->subharm_phase[j] = (double *) malloc((c[i].Injectharm->Nsubharm) * sizeof(double))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
	    }
	  break;
	case CNUM_INJECTTRANSIT:
	  for(j=0;j<c[i].Injecttransit->Nparam;j++)
	    {
	      if((c[i].Injecttransit->paraminject[j] = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  break;
	case CNUM_STARSPOT:
	  if(c[i].Starspot->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].Starspot->period = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Starspot->period[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  if((c[i].Starspot->a = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->b = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->chi = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->inclination = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->alpha = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->psi0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->mconst = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Starspot->chisq = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_BLS:
#ifdef PARALLEL
	  if((c[i].Bls->p = (double **) malloc(p->Nproc_allow*sizeof(double *))) == NULL ||
	     (c[i].Bls->sizepvec = (int *) malloc(p->Nproc_allow*sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < p->Nproc_allow; j++) {
	    c[i].Bls->p[j] = NULL;
	    c[i].Bls->sizepvec[j] = 0;
	    /*if((c[i].Bls->p[j] = (double *) malloc((c[i].Bls->nf+1)*sizeof(double))) == NULL)
	      error(ERR_MEMALLOC);*/
	  }
#endif
	  if((c[i].Bls->sizeuv = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Bls->u = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->v = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->nf2 = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Bls->fmin = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < Nlcs; j++)
	    c[i].Bls->sizeuv[j] = 0;
	  if((c[i].Bls->bper = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->bt0 = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->bpow = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->sde = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->snval = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->depth = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->qtran = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->chisqrplus = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->chisqrminus = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->bperpos = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->meanmagval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->fraconenight = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->i1 = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->i2 = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->i1_ph = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->i2_ph = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->nt = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->Nt = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->Nbefore = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->Nafter = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].Bls->rednoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->whitenoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->sigtopink = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->qingress = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->OOTmag = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Bls->nf_val = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Bls->df_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->A_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->subsample_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->nbins_val = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Bls->minper_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Bls->maxper_val = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  if(c[i].Bls->rflag == 1 || c[i].Bls->rflag == 2) {
	    if((c[i].Bls->rmin_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Bls->rmax_val = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if(c[i].Bls->rflag == 2) {
	      if((c[i].Bls->rho_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].Bls->minexpdurfrac_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].Bls->maxexpdurfrac_val = (double *) malloc(Nlcs * sizeof(double))) == NULL) {
		vt_error(ERR_MEMALLOC);
	      }
	    }
	  } else {
	    if((c[i].Bls->qmin_val = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	       (c[i].Bls->qmax_val = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  for(j=0;j<Nlcs;j++)
	    {
	      if((c[i].Bls->bper[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->bt0[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->bpow[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->sde[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->snval[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->depth[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->qtran[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->chisqrplus[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->fraconenight[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->i1[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->i2[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->i1_ph[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->i2_ph[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->nt[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->Nt[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->Nbefore[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->Nafter[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		 (c[i].Bls->rednoise[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->whitenoise[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->sigtopink[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->qingress[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->OOTmag[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].Bls->extraparams) {
	    if((c[i].Bls->srsum = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->ressig = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->dipsig = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->srshift = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->srsig = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->snrextra = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->dsp = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->dspg = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->freqlow = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->freqhigh = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->logprob = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->peakarea = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->peakmean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->peakdev = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->lomblog = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->ntv = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	       (c[i].Bls->gezadsp = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->ootsig = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->trsig = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->ootdftf = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->ootdfta = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->binsignaltonoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->maxphasegap = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->depth1_2tran = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->depth2_2tran = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->delchi2_2tran = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->sr_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->srsum_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->q_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->epoch_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->H_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->L_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->depth_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->nt_sec = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	       (c[i].Bls->Nt_sec = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	       (c[i].Bls->sigtopink_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->deltachi2transit_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->binsignaltonoise_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->phaseoffset_sec = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->harmmean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->fundA = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->fundB = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->harmA = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->harmB = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->harmamp = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->harmdeltachi2 = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++)
	      {
		if((c[i].Bls->srsum[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->ressig[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->dipsig[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->srshift[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->srsig[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->snrextra[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->dsp[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->dspg[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->freqlow[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->freqhigh[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->logprob[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->peakarea[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->peakmean[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->peakdev[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->lomblog[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->ntv[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		   (c[i].Bls->gezadsp[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->ootsig[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->trsig[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->ootdftf[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->ootdfta[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->binsignaltonoise[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->maxphasegap[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->depth1_2tran[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->depth2_2tran[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->delchi2_2tran[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->sr_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->srsum_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->q_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->epoch_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->H_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->L_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->depth_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->nt_sec[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		   (c[i].Bls->Nt_sec[j] = (int *) malloc(c[i].Bls->Npeak * sizeof(int))) == NULL ||
		   (c[i].Bls->sigtopink_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->deltachi2transit_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->binsignaltonoise_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->phaseoffset_sec[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->harmmean[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->fundA[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->fundB[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->harmA[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->harmB[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->harmamp[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		   (c[i].Bls->harmdeltachi2[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	  }
	  if(c[i].Bls->domedfiltsn) {
	    if((c[i].Bls->medfiltsn = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->medfiltpeakheight = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->medfiltlocalmean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].Bls->medfiltnoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++) {
	      if((c[i].Bls->medfiltsn[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->medfiltpeakheight[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->medfiltlocalmean[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL ||
		 (c[i].Bls->medfiltnoise[j] = (double *) malloc(c[i].Bls->Npeak * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;
	case CNUM_FINDBLENDS:

	  if((c[i].FindBlends->varx = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].FindBlends->vary = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].FindBlends->varnames = (char **) malloc(Nlcs * sizeof(char *))) == NULL ||
	     (c[i].FindBlends->varblendnames = (char **) malloc(Nlcs * sizeof(char *))) == NULL ||
	     (c[i].FindBlends->blendamps = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      if((c[i].FindBlends->varnames[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL ||
		 (c[i].FindBlends->varblendnames[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].FindBlends->pertype != PERTYPE_SPECIFIED) {
	    if((c[i].FindBlends->periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++) {
	      if((c[i].FindBlends->periods[j] = (double *) malloc(sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;
	case CNUM_FIXPERBLS:
	  if(c[i].BlsFixPer->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixPer->period = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].BlsFixPer->period[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  if((c[i].BlsFixPer->sizeuv = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->u = (double **) calloc(Nlcs, sizeof(double *))) == NULL ||
	     (c[i].BlsFixPer->v = (double **) calloc(Nlcs, sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j<Nlcs; j++)
	    c[i].BlsFixPer->sizeuv[j] = 0;
	  if((c[i].BlsFixPer->bpow = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->bt0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->sde = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->snval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->depth = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->qtran = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->chisqrplus = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->chisqrminus = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->meanmagval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->fraconenight = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->i1 = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->i2 = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->i1_ph = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->i2_ph = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->nt = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->Nt = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->Nbefore = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->Nafter = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPer->rednoise = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->whitenoise = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->sigtopink = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->qingress = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPer->OOTmag = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_BLSFIXDURTC:
	  if(c[i].BlsFixDurTc->durtype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixDurTc->inputdur = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixDurTc->TCtype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixDurTc->inputTC = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixDurTc->fixdepth) {
	    if(c[i].BlsFixDurTc->depthtype != PERTYPE_SPECIFIED)
	      {
		if((c[i].BlsFixDurTc->inputdepth = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	    if(c[i].BlsFixDurTc->qgresstype != PERTYPE_SPECIFIED)
	      {
		if((c[i].BlsFixDurTc->inputqgress = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	  }
#ifdef PARALLEL
	  if((c[i].BlsFixDurTc->p = (double **) malloc(p->Nproc_allow*sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->size_p = (int *) malloc(p->Nproc_allow*sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < p->Nproc_allow; j++) {
	    c[i].BlsFixDurTc->p[j] = NULL;
	    c[i].BlsFixDurTc->size_p[j] = 0;
	  }
#endif
	  if((c[i].BlsFixDurTc->sizeuv = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixDurTc->u = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixDurTc->v = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixDurTc->nf2 = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixDurTc->fmin = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < Nlcs; j++)
	    c[i].BlsFixDurTc->sizeuv[j] = 0;
	  if((c[i].BlsFixDurTc->bper = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->bt0 = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->bpow = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->sde = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->snval = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->depth = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->qtran = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->chisqrplus = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->chisqrminus = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixDurTc->bperpos = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixDurTc->meanmagval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixDurTc->fraconenight = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->nt = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].BlsFixDurTc->Nt = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].BlsFixDurTc->Nbefore = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].BlsFixDurTc->Nafter = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	     (c[i].BlsFixDurTc->rednoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->whitenoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->sigtopink = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->qingress = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].BlsFixDurTc->OOTmag = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    {
	      if((c[i].BlsFixDurTc->bper[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->bt0[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->bpow[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->sde[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->snval[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->depth[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->qtran[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->chisqrplus[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->fraconenight[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->nt[j] = (int *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(int))) == NULL ||
		 (c[i].BlsFixDurTc->Nt[j] = (int *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(int))) == NULL ||
		 (c[i].BlsFixDurTc->Nbefore[j] = (int *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(int))) == NULL ||
		 (c[i].BlsFixDurTc->Nafter[j] = (int *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(int))) == NULL ||
		 (c[i].BlsFixDurTc->rednoise[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->whitenoise[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->sigtopink[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->qingress[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->OOTmag[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixDurTc->domedfiltsn) {
	    if((c[i].BlsFixDurTc->medfiltsn = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].BlsFixDurTc->medfiltpeakheight = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].BlsFixDurTc->medfiltlocalmean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	       (c[i].BlsFixDurTc->medfiltnoise = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=0;j<Nlcs;j++) {
	      if((c[i].BlsFixDurTc->medfiltsn[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->medfiltpeakheight[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->medfiltlocalmean[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL ||
		 (c[i].BlsFixDurTc->medfiltnoise[j] = (double *) malloc(c[i].BlsFixDurTc->Npeak * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  }
	  break;
	case CNUM_BLSFIXPERDURTC:
	  if(c[i].BlsFixPerDurTc->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixPerDurTc->inputper = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixPerDurTc->durtype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixPerDurTc->inputdur = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixPerDurTc->TCtype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].BlsFixPerDurTc->inputTC = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  if(c[i].BlsFixPerDurTc->fixdepth) {
	    if(c[i].BlsFixPerDurTc->depthtype != PERTYPE_SPECIFIED)
	      {
		if((c[i].BlsFixPerDurTc->inputdepth = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	    if(c[i].BlsFixPerDurTc->qgresstype != PERTYPE_SPECIFIED)
	      {
		if((c[i].BlsFixPerDurTc->inputqgress = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	  }
	  if((c[i].BlsFixPerDurTc->sizeuv = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPerDurTc->u = (double **) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->v = (double **) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < Nlcs; j++)
	    c[i].BlsFixPerDurTc->sizeuv[j] = 0;
	  if((c[i].BlsFixPerDurTc->depth = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->qtran = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->chisqrplus = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->meanmagval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->fraconenight = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->nt = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPerDurTc->Nt = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPerDurTc->Nbefore = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPerDurTc->Nafter = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].BlsFixPerDurTc->rednoise = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->whitenoise = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->sigtopink = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->qingress = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].BlsFixPerDurTc->OOTmag = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_SOFTENEDTRANSIT:
	  if((c[i].SoftenedTransit->period = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->T0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->eta = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->cval = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->delta = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->mconst = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].SoftenedTransit->chisq = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  if(c[i].SoftenedTransit->dokillharm)
	    {
	      if((c[i].SoftenedTransit->subharmA = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
		 (c[i].SoftenedTransit->subharmB = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
		 (c[i].SoftenedTransit->harmA = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
		 (c[i].SoftenedTransit->harmB = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
		 (c[i].SoftenedTransit->fundA = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].SoftenedTransit->fundB = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].SoftenedTransit->per_harm_out = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		{
		  if((c[i].SoftenedTransit->subharmA[j] = (double *) malloc(c[i].SoftenedTransit->nsubharm * sizeof(double))) == NULL ||
		     (c[i].SoftenedTransit->subharmB[j] = (double *) malloc(c[i].SoftenedTransit->nsubharm * sizeof(double))) == NULL ||
		     (c[i].SoftenedTransit->harmA[j] = (double *) malloc(c[i].SoftenedTransit->nharm * sizeof(double))) == NULL ||
		     (c[i].SoftenedTransit->harmB[j] = (double *) malloc(c[i].SoftenedTransit->nharm * sizeof(double))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
	    }
	  break;
	case CNUM_MANDELAGOLTRANSIT:
	  if((c[i].MandelAgolTransit->period = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->T0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->r = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->a = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->sin_i = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->inc = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->bimpact = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->e = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->omega = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->K = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->gamma = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->mconst = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MandelAgolTransit->ldcoeffs = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].MandelAgolTransit->chisq = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<Nlcs;j++)
	    if((c[i].MandelAgolTransit->ldcoeffs[j] = (double *) malloc(4*sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_MICROLENS:
	  if((c[i].MicroLens->f0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MicroLens->f1 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MicroLens->u0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MicroLens->t0 = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MicroLens->tmax = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].MicroLens->chi2_ = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  break;
	case CNUM_SYSREM:
	  /* We'll initialize Sysrem here, including reading in the initial airmass terms */
	  if(!p->headeronly && !p->inputlistformat &&
	     !p->showinputlcformat)
	    initialize_sysrem(c[i].Sysrem,Nlcs,p->matchstringid);
	  break;
	case CNUM_TFA:
	  /* Note we'll initialize the tfa here, including reading in the trend light curves and inverting the tfa design matrix - this will be slow depending on the number of trends included to filter */
	  if(!p->headeronly && !p->inputlistformat &&
	     !p->showinputlcformat)
	    {
	      if(!p->matchstringid) 
		c[i].require_sort = 1;
	      initialize_tfa(c[i].TFA,p);
	      if((c[i].TFA->ave_out = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].TFA->rms_out = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  break;

	case CNUM_TFA_SR:
	  /* Note we'll initialize the tfa here, including reading in the trend light curves and inverting the tfa design matrix - this will be slow depending on the number of trends included to filter */
	  if(!p->headeronly && !p->inputlistformat &&
	     !p->showinputlcformat)
	    {
	      if(!p->matchstringid) 
		c[i].require_sort = 1;
	      initialize_tfa_sr(c[i].TFA_SR, Nlcs, p);
	      if((c[i].TFA_SR->ave_out = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
		 (c[i].TFA_SR->rms_out = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      if((c[i].TFA_SR->use_bin || c[i].TFA_SR->use_harm) && c[i].TFA_SR->use_period && c[i].TFA_SR->pertype != PERTYPE_SPECIFIED && c[i].TFA_SR->pertype != PERTYPE_FIX)
		{
		  if((c[i].TFA_SR->periods = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  for(j=0;j<Nlcs;j++)
		    if((c[i].TFA_SR->periods[j] = (double *) malloc(sizeof(double))) == NULL)
		      vt_error(ERR_MEMALLOC);
		}
	    }
	  break;

	case CNUM_PHASE:
	  if(c[i].Phase->pertype != PERTYPE_SPECIFIED)
	    {
	      if((c[i].Phase->period = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(j=0;j<Nlcs;j++)
		if((c[i].Phase->period[j] = (double *) malloc(sizeof(double))) == NULL)
		  vt_error(ERR_MEMALLOC);
	    }
	  break;
	case CNUM_PRINT:
	  for(j=0; j < c[i].PrintCommand->Nvars; j++) {
	    switch(c[i].PrintCommand->vars[j]->datatype) {
	    case VARTOOLS_TYPE_NUMERIC:
	    case VARTOOLS_TYPE_CONVERTJD:
	    case VARTOOLS_TYPE_DOUBLE:
	      if((dblptr = (double *) malloc(Nlcs * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) dblptr;
	      break;
	    case VARTOOLS_TYPE_FLOAT:
	      if((fltptr = (float *) malloc(Nlcs * sizeof(float))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) fltptr;
	      break;
	    case VARTOOLS_TYPE_INT:
	      if((intptr = (int *) malloc(Nlcs * sizeof(int))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) intptr;
	      break;
	    case VARTOOLS_TYPE_SHORT:
	      if((shortptr = (short *) malloc(Nlcs * sizeof(short))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) shortptr;
	      break;
	    case VARTOOLS_TYPE_LONG:
	      if((longptr = (long *) malloc(Nlcs * sizeof(long))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) longptr;
	      break;
	    case VARTOOLS_TYPE_CHAR:
	      if((charptr = (char *) malloc(Nlcs * sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	      c[i].PrintCommand->dataptr[j] = (void *) charptr;
	      break;
	    case VARTOOLS_TYPE_STRING:
	      if((stringptr = (char **) malloc(Nlcs * sizeof(char *))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(k=0; k < Nlcs; k++) {
		if((stringptr[k] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	      c[i].PrintCommand->dataptr[j] = (void *) stringptr;
	      break;
	    }
	  }
	  break;
	case CNUM_DFTCLEAN:
	  if((c[i].Dftclean->peakfreqs_dirty = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->peakpows_dirty = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->SNR_dirty = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->peakfreqs_clean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->peakpows_clean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->SNR_clean = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Dftclean->aveper_dirty = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->stdper_dirty = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->aveper_noclip_dirty = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->stdper_noclip_dirty = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->aveper_clean = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->stdper_clean = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->aveper_noclip_clean = (double *) malloc(Nlcs * sizeof(double))) == NULL ||
	     (c[i].Dftclean->stdper_noclip_clean = (double *) malloc(Nlcs * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  if(c[i].Dftclean->Npeaks_dirty > 0)
	    {
	      for(j=0;j<Nlcs;j++)
		{
		  if((c[i].Dftclean->peakfreqs_dirty[j] = (double *) malloc(c[i].Dftclean->Npeaks_dirty * sizeof(double))) == NULL ||
		     (c[i].Dftclean->peakpows_dirty[j] = (double *) malloc(c[i].Dftclean->Npeaks_dirty * sizeof(double))) == NULL ||
		     (c[i].Dftclean->SNR_dirty[j] = (double *) malloc(c[i].Dftclean->Npeaks_dirty * sizeof(double))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
	    }
	  if(c[i].Dftclean->Npeaks_clean > 0)
	    {
	      for(j=0; j<Nlcs;j++)
		{
		  if((c[i].Dftclean->peakfreqs_clean[j] = (double *) malloc(c[i].Dftclean->Npeaks_clean * sizeof(double))) == NULL ||
		     (c[i].Dftclean->peakpows_clean[j] = (double *) malloc(c[i].Dftclean->Npeaks_clean * sizeof(double))) == NULL ||
		     (c[i].Dftclean->SNR_clean[j] = (double *) malloc(c[i].Dftclean->Npeaks_clean * sizeof(double))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
	    }
	  break;
	case CNUM_LINFIT:
	  if((c[i].Linfit->param_outvals = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Linfit->param_uncertainties = (double **) malloc(Nlcs * sizeof(double *))) == NULL ||
	     (c[i].Linfit->numrej = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	     (c[i].Linfit->iternum = (int *) malloc(Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j = 0; j < Nlcs; j++)
	    {
	      if((c[i].Linfit->param_outvals[j] = (double *) malloc(c[i].Linfit->Nparams * sizeof(double))) == NULL ||
		 (c[i].Linfit->param_uncertainties[j] = (double *) malloc(c[i].Linfit->Nparams * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  break;
	case CNUM_NONLINFIT:
	  if(c[i].Nonlinfit->use_covar) {
	    if((c[i].Nonlinfit->Corr_sizemat = (int *) malloc(Nlcs * sizeof(int))) == NULL ||
	       (c[i].Nonlinfit->Corr_mat1 = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	       (c[i].Nonlinfit->Corr_mat2 = (double ***) malloc(Nlcs * sizeof(double **))) == NULL ||
	       (c[i].Nonlinfit->Corr_Nvec = (int **) malloc(Nlcs * sizeof(int *))) == NULL ||
	       (c[i].Nonlinfit->Corr_store_NJD = (int *) malloc(Nlcs * sizeof(int))) == NULL) 
	      vt_error(ERR_MEMALLOC);
	    for(j=0; j < Nlcs; j++) {
	      c[i].Nonlinfit->Corr_sizemat[j] = 0;
	      c[i].Nonlinfit->Corr_store_NJD[j] = 0;
	      c[i].Nonlinfit->Corr_Nvec[j] = NULL;
	      c[i].Nonlinfit->Corr_mat1[j] = NULL;
	      c[i].Nonlinfit->Corr_mat2[j] = NULL;
	    }
	  }
	  break;
	case CNUM_WWZ:
	  break;
	case CNUM_MATCHCOMMAND:
	  InitMatchCommand(p, c[i].MatchCommand, 0, 0);
	  break;
	case CNUM_STATS:
	  if((c[i].Stats->statsout = (double **) malloc(Nlcs * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0; j < Nlcs; j++)
	    {
	      if((c[i].Stats->statsout[j] = (double *) malloc(c[i].Stats->Nstatstot * sizeof(double))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  break;
	case CNUM_IF:
	  if(c[i].IfCommand->iftype == VARTOOLS_IFTYPE_IF) {
	    if((c[i].IfCommand->ifs->wasfoundtrue = (char *) malloc(Nlcs * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  break;
#ifdef _HAVE_PYTHON
	case CNUM_PYTHON:
	  InitPythonCommand(p, c[i].PythonCommand, Nlcs);
	  break;
#endif
#ifdef _HAVE_R
	case CNUM_R:
	  InitRCommand(p, c[i].RCommand, Nlcs);
	  break;
#endif
	default:
	  break;
	}
    }



}


/* ===========================================================================
 * FreeCommands
 *
 * Release all per-command heap allocations made by parsecommandline(),
 * InitCommands() and the command run functions, at pipeline teardown
 * (vartools_free_pipeline).  The standalone CLI never frees these -- the
 * process simply exits -- so this path is exercised only by libvartools.
 *
 * IMPORTANT ownership rules (why this is a cnum-dispatched mirror and not a
 * generic "free every pointer" sweep):
 *   - The Command struct is NOT zero-initialised (increaseNcommands only sets
 *     a handful of fields), so an unallocated pointer member holds garbage.
 *     We must therefore free a member ONLY under the same condition that
 *     allocated it -- mirroring InitCommands/parse exactly -- never "free if
 *     non-NULL".
 *   - Arrays registered through RegisterDataFromLightCurve /
 *     RegisterDataFromInputList (address-of taken, e.g. Phase->T0,
 *     Binlc->t0listval, Resample->tstart) are owned by the LC data registry
 *     and freed by FreeDataFromLightCurve(); we must NOT touch them here.
 *   - _Variable*, _Expression* and OutColumn* members point at objects owned
 *     by the variable/expression/outcolumn machinery; not freed here.
 *
 * `slots` is the per-LC array length InitCommands used (see its Nlcs logic).
 * ===========================================================================
 */

/* Shared per-command parameter machinery, allocated by parse_setparam_expr()
   and parse_setparam_existingvariable() for whichever commands use the
   VT_PARAM "expr"/"var" source forms.  Both counts are reliably zero-
   initialised for every command (increaseNcommands / pipeline_api), so these
   count-guarded loops are safe to run unconditionally.  The _Expression** and
   _Variable** array *elements* are caller/registry-owned addresses; we free
   only the arrays themselves and the strings we malloc'd.  (prior_var_
   linkedcolumns is declared but never allocated anywhere, so it is left
   alone.) */
/* Free a [slots][*] 2-D array: every row (free(NULL) is a no-op) then the
   row-pointer array.  void* so one helper serves double** and int** callers.
   Used for the periodogram peak/whiten arrays, whose outer dimension is
   InitCommands' Nlcs == FreeCommands' slots and whose rows are all allocated
   together when the outer array is. */
static void free_2d(void *arr2d, int slots)
{
  void **arr = (void **) arr2d;
  int j;
  if (!arr) return;
  for (j = 0; j < slots; j++)
    free(arr[j]);
  free(arr);
}

static void free_shared_params(Command *c)
{
  int k;
  for (k = 0; k < c->N_setparam_expr; k++)
    free(c->setparam_EvalExprStrings[k]);
  if (c->N_setparam_expr) {
    free(c->setparam_EvalExprStrings);
    free(c->setparam_EvalExpressions);
  }
  for (k = 0; k < c->N_prior_vars; k++)
    free(c->prior_var_names[k]);
  if (c->N_prior_vars) {
    free(c->prior_var_datatypes);
    free(c->prior_var_vectortypes);
    free(c->prior_var_names);
    free(c->prior_vars);
  }
  /* command_outcolumn_suffix is allocated for every command in
     parsecommandline (either the -columnsuffix argument or an auto-generated
     index string) and is never freed elsewhere. */
  free(c->command_outcolumn_suffix);
}

/* -BLSFixPer: command-owned work arrays (period in list mode is registry-
   owned and freed elsewhere).  u is calloc'd so u[i] is NULL for LCs never
   processed -- free() of NULL is safe. */
static void free_bls_fix_per(_BlsFixPer *bls, int slots)
{
  int i;

  for (i = 0; i < slots; i++) {
    free(bls->u[i]);
    free(bls->v[i]);
    if (bls->pertype != PERTYPE_SPECIFIED)
      free(bls->period[i]);
  }
  if (bls->pertype != PERTYPE_SPECIFIED)
    free(bls->period);
  free(bls->u);
  free(bls->v);
  free(bls->sizeuv);
  free(bls->bpow);
  free(bls->bt0);
  free(bls->sde);
  free(bls->snval);
  free(bls->depth);
  free(bls->qtran);
  free(bls->chisqrplus);
  free(bls->chisqrminus);
  free(bls->meanmagval);
  free(bls->fraconenight);
  free(bls->i1);
  free(bls->i2);
  free(bls->i1_ph);
  free(bls->i2_ph);
  free(bls->nt);
  free(bls->Nt);
  free(bls->Nbefore);
  free(bls->Nafter);
  free(bls->rednoise);
  free(bls->whitenoise);
  free(bls->sigtopink);
  free(bls->qingress);
  free(bls->OOTmag);
  free(bls);
}

/* -LS */
static void free_ls(_Ls *l, int slots)
{
  int j;
  for (j = 0; j < slots; j++) {
    free(l->peakperiods[j]);
    free(l->peakvalues[j]);
    free(l->peakFAP[j]);
    free(l->SNRvalues[j]);
  }
  free(l->peakperiods);
  free(l->peakvalues);
  free(l->peakFAP);
  free(l->SNRvalues);
  free(l->minp_vals);
  free(l->maxp_vals);
  free(l->subsample_vals);
  if (l->fixperiodSNR) {
    free(l->fixperiodSNR_peakvalues);
    free(l->fixperiodSNR_SNRvalues);
    free(l->fixperiodSNR_FAPvalues);
    if (l->fixperiodSNR_pertype != PERTYPE_SPECIFIED) {
      for (j = 0; j < slots; j++)
        free(l->fixperiodSNR_periods[j]);
      free(l->fixperiodSNR_periods);
    }
  }
  free(l);
}

/* -Phase: period is command-owned; T0 is registry-owned (not freed here). */
static void free_phase(_Phase *ph, int slots)
{
  int j;
  if (ph->pertype != PERTYPE_SPECIFIED) {
    for (j = 0; j < slots; j++)
      free(ph->period[j]);
    free(ph->period);
  }
  if (ph->phasevarname)   /* reliably NULL-or-malloc'd in parsecommandline */
    free(ph->phasevarname);
  free(ph);
}

/* -binlc: binvarstring is reliably NULL-or-malloc'd; the per-variable arrays
   are allocated (binlc.c) only when binvarstring is set, with Nvar entries.
   binvars[] are borrowed _Variable* (not freed).  t0listval is registry-
   owned.  t0exprstring exists only for T0source==PERTYPE_EXPR. */
static void free_binlc(_Binlc *b)
{
  int k;
  if (b->binvarstring) {
    for (k = 0; k < b->Nvar; k++)
      free(b->binvarnames[k]);
    free(b->binvarnames);
    free(b->binstats);
    free(b->binvars);
    free(b->pctval);
    free(b->binvarstring);
  }
  if (b->t0exprstring)   /* NULL-initialised in parsecommandline */
    free(b->t0exprstring);
  free(b);
}

/* -resample: value arrays (tstart/tstop/Nresamp/delt/minsep) are registry-
   owned (RegisterDataFromInputList) and freed elsewhere.  Only the
   expression strings and the fixed-file buffers are command-owned.
   NOTE: minsep_exprstring and the file-"list"-mode resample_filenames are
   not yet freed here (their allocation conditions need a reliable guard);
   tracked as a follow-up -- they only leak in rarely-used paths. */
static void free_resample(_Resample *r)
{
  /* These are NULL-initialised in ParseResampleCommand, so a non-NULL test is
     safe and does not depend on the *_source fields (which run paths mutate). */
  if (r->tstart_exprstring)      free(r->tstart_exprstring);
  if (r->tstop_exprstring)       free(r->tstop_exprstring);
  if (r->delt_exprstring)        free(r->delt_exprstring);
  if (r->Nresamp_exprstring)     free(r->Nresamp_exprstring);
  if (r->minsep_exprstring)      free(r->minsep_exprstring);
  if (r->resample_filename_fix)  free(r->resample_filename_fix);
  if (r->t_resamp)               free(r->t_resamp);
  /* file-"list"-mode resample_filenames[] is left to a later pass. */
  free(r);
}

/* -o (CNUM_OUTPUTLCS).  The five parallel arrays (variables/varnames/
   printfformats/descriptions/units) are allocated together whenever Nvar>0
   by either the "allcols" path (analytic.c) or ParseOutputColumnFormat; each
   element of varnames/printfformats/descriptions/units is a MAXLEN buffer,
   while variables[] holds registry-owned _Variable* (not freed here).  All
   five array pointers plus outnamecommand are NULL-initialised in the parser,
   so a non-NULL test is safe.  inputlistoutnames is registry-owned
   (RegisterDataFromInputList) and must NOT be freed. */
static void free_outputlcs(_Outputlcs *o)
{
  int k;
  for (k = 0; k < o->Nvar; k++) {
    if (o->varnames)      free(o->varnames[k]);
    if (o->printfformats) free(o->printfformats[k]);
    if (o->descriptions)  free(o->descriptions[k]);
    if (o->units)         free(o->units[k]);
  }
  if (o->variables)     free(o->variables);
  if (o->varnames)      free(o->varnames);
  if (o->printfformats) free(o->printfformats);
  if (o->descriptions)  free(o->descriptions);
  if (o->units)         free(o->units);
  if (o->outnamecommand) free(o->outnamecommand);
  free(o);
}

/* -PDM / -FTP / -matchedfilter are all memset-zeroed at parse, so every
   unallocated pointer is NULL and plain free() (a no-op on NULL) is safe --
   no need to mirror allocation conditions.  The _Variable and _Expression
   parameter sources, the fixperiodSNR OutColumns, the maskvars, and FTP's
   registry-owned template_filenames[] are owned elsewhere and NOT freed. */
static void free_pdm(_PDM *c, int slots)
{
  free_2d(c->peakperiods, slots);
  free_2d(c->peakvalues, slots);
  free_2d(c->peakSNR, slots);
  free_2d(c->peakFAP, slots);
  free_2d(c->avetheta_whiten, slots);
  free_2d(c->rmstheta_whiten, slots);
  free_2d(c->fixperiodSNR_periods, slots);
  free(c->avetheta);
  free(c->rmstheta);
  free(c->minp_vals);
  free(c->maxp_vals);
  free(c->subsample_vals);
  free(c->finetune_vals);
  free(c->Nbin_vals);
  free(c->Nc_vals);
  free(c->dphi_vals);
  free(c->fixperiodSNR_peakvalues);
  free(c->fixperiodSNR_peakSNR);
  free(c->fixperiodSNR_peakFAP);
  free(c);
}

static void free_ftp(_FTP *c, int slots)
{
  free_2d(c->peakperiods, slots);
  free_2d(c->peakvalues, slots);
  free_2d(c->peakSNR, slots);
  free_2d(c->peakNegAmp, slots);
  free_2d(c->peakTheta, slots);
  free_2d(c->peakFAP, slots);
  free_2d(c->avepower_whiten, slots);
  free_2d(c->rmspower_whiten, slots);
  free_2d(c->fixperiodSNR_periods, slots);
  free(c->avepower);
  free(c->rmspower);
  free(c->minp_vals);
  free(c->maxp_vals);
  free(c->subsample_vals);
  free(c->finetune_vals);
  free(c->fixperiodSNR_peakvalues);
  free(c->fixperiodSNR_peakSNR);
  free(c->fixperiodSNR_peakNegAmp);
  free(c->fixperiodSNR_peakTheta);
  free(c->fixperiodSNR_peakFAP);
  free(c->cn);
  free(c->sn);
  free(c->cn_source);
  free(c->sn_source);
  free(c->cn_lit);
  free(c->sn_lit);
  free(c->cn_var);   /* array only; the _Variable* elements are machinery-owned */
  free(c->sn_var);
  free(c->cn_expr);  /* array only; the _Expression* elements are machinery-owned */
  free(c->sn_expr);
  free(c->template_path);
  free(c);
}

static void free_matchedfilter(_MatchedFilter *c, int slots)
{
  int k;
  free_2d(c->peaktimes, slots);
  free_2d(c->peakSNR, slots);
  free_2d(c->peakamps, slots);
  free(c->mean_snr);
  free(c->rms_snr);
  for (k = 0; k < 3; k++)
    free(c->p[k].vals);
  free(c->support.vals);
  free(c->min_sep.vals);
  free(c->file_path);
  free(c->file_t);
  free(c->file_g);
  free(c->expr_string);
  free(c->expr_varname);
  free(c);
}

/* -aov / -aov_harm.  Structs are not zero-initialised, so these mirror the
   CNUM_AOV / CNUM_HARMAOV allocations in InitCommands: the peak and whiten
   2-D arrays and the *_vals 1-D arrays are allocated unconditionally (the
   whiten arrays too, regardless of the whiten flag); the fixperiodSNR arrays
   only when that option is set, and the resolved-period 2-D array only when
   the period is not caller-SPECIFIED.  _Variable/_Expression sources, the
   fixperiodSNR OutColumn and the maskvar are machinery-owned, not freed. */
static void free_aov(_Aov *c, int slots)
{
  free_2d(c->peakperiods, slots);
  free_2d(c->peakvalues, slots);
  free_2d(c->peakSNR, slots);
  free_2d(c->peakFAP, slots);
  free_2d(c->aveaov_whiten, slots);
  free_2d(c->rmsaov_whiten, slots);
  free(c->aveaov);
  free(c->rmsaov);
  free(c->minp_vals);
  free(c->maxp_vals);
  free(c->subsample_vals);
  free(c->finetune_vals);
  free(c->Nbin_vals);
  if (c->fixperiodSNR) {
    free(c->fixperiodSNR_peakvalues);
    free(c->fixperiodSNR_peakSNR);
    free(c->fixperiodSNR_peakFAP);
    if (c->fixperiodSNR_pertype != PERTYPE_SPECIFIED)
      free_2d(c->fixperiodSNR_periods, slots);
  }
  free(c);
}

static void free_aov_harm(_AovHarm *c, int slots)
{
  free_2d(c->peakperiods, slots);
  free_2d(c->peakvalues, slots);
  free_2d(c->peakSNR, slots);
  free_2d(c->peakFAP, slots);
  free_2d(c->peakNharm, slots);
  free_2d(c->aveaov_whiten, slots);
  free_2d(c->rmsaov_whiten, slots);
  free(c->aveaov);
  free(c->rmsaov);
  free(c->minp_vals);
  free(c->maxp_vals);
  free(c->subsample_vals);
  free(c->finetune_vals);
  free(c->Nharm_vals);
  if (c->fixperiodSNR) {
    free(c->fixperiodSNR_peakvalues);
    free(c->fixperiodSNR_peakSNR);
    free(c->fixperiodSNR_peakFAP);
    if (c->fixperiodSNR_pertype != PERTYPE_SPECIFIED)
      free_2d(c->fixperiodSNR_periods, slots);
  }
  free(c);
}

/* -dftclean.  Not zero-initialised; mirrors CNUM_DFTCLEAN in InitCommands.
   The six outer peak 2-D arrays are allocated unconditionally, but their rows
   only when Npeaks_dirty / Npeaks_clean > 0 (the outer array elements are
   otherwise uninitialised), so the row frees are gated on the same counts.
   maskvar is machinery-owned. */
static void free_dftclean(_Dftclean *c, int slots)
{
  int j;
  if (c->Npeaks_dirty > 0)
    for (j = 0; j < slots; j++) {
      free(c->peakfreqs_dirty[j]);
      free(c->peakpows_dirty[j]);
      free(c->SNR_dirty[j]);
    }
  free(c->peakfreqs_dirty);
  free(c->peakpows_dirty);
  free(c->SNR_dirty);
  if (c->Npeaks_clean > 0)
    for (j = 0; j < slots; j++) {
      free(c->peakfreqs_clean[j]);
      free(c->peakpows_clean[j]);
      free(c->SNR_clean[j]);
    }
  free(c->peakfreqs_clean);
  free(c->peakpows_clean);
  free(c->SNR_clean);
  free(c->aveper_dirty);
  free(c->stdper_dirty);
  free(c->aveper_noclip_dirty);
  free(c->stdper_noclip_dirty);
  free(c->aveper_clean);
  free(c->stdper_clean);
  free(c->aveper_noclip_clean);
  free(c->stdper_noclip_clean);
  free(c);
}

/* -Killharm / -harmonicfilter.  Not zero-initialised; mirrors CNUM_KILLHARM
   in InitCommands plus the parse-time fixedperiods allocation.
     - periods[slots][Nper] is command-owned for every pertype EXCEPT
       PERTYPE_SPECIFIED (list mode), where it is registry-owned
       (RegisterDataFromInputList) and must NOT be freed.
     - subharmA/B and harmA/B are 3-D [slots][Nper][Nsubharm|Nharm];
       fundA/B and amp are 2-D [slots][Nper]; mean is 1-D [slots].  All are
       allocated unconditionally in InitCommands.
     - the fixedperiods family is parse-allocated only for PERTYPE_FIX; the
       fixedperiods_var/_expr array *elements* are machinery-owned, so only
       the arrays themselves are freed. */
static void free_killharm(_Killharm *c, int slots)
{
  int j, k;
  if (c->pertype != PERTYPE_SPECIFIED)
    free_2d(c->periods, slots);
  for (j = 0; j < slots; j++) {
    for (k = 0; k < c->Nper; k++) {
      free(c->subharmA[j][k]);
      free(c->subharmB[j][k]);
      free(c->harmA[j][k]);
      free(c->harmB[j][k]);
    }
    free(c->subharmA[j]);
    free(c->subharmB[j]);
    free(c->harmA[j]);
    free(c->harmB[j]);
    free(c->fundA[j]);
    free(c->fundB[j]);
    free(c->amp[j]);
  }
  free(c->subharmA);
  free(c->subharmB);
  free(c->harmA);
  free(c->harmB);
  free(c->fundA);
  free(c->fundB);
  free(c->amp);
  free(c->mean);
  if (c->pertype == PERTYPE_FIX) {
    free(c->fixedperiods);
    free(c->fixedperiods_source);
    free(c->fixedperiods_var);
    free(c->fixedperiods_expr);
  }
  free(c);
}

/* -Injectharm.  Not zero-initialised; mirrors CNUM_INJECTHARM in InitCommands
   plus the parse-time harmonic/subharmonic parameter allocation.
     - periods[slots][1] is command-owned unless PERTYPE_SPECIFIED (list mode,
       registry-owned).  periodinject[slots] and the harm_amp/harm_phase
       [slots][Nharm+1] rows are always allocated; the subharm_amp/subharm_phase
       outer arrays are always allocated but their rows only when Nsubharm>0.
     - the harm_* parameter arrays (size Nharm+1) are always parse-allocated;
       the subharm_* arrays only when Nsubharm>0.  The _var/_expr arrays hold
       machinery-owned pointers and the *spec arrays hold registry-owned
       per-harmonic vectors (RegisterDataFromInputList), so only the arrays
       themselves are freed.  fixperiod_var/_expr are machinery-owned. */
static void free_injectharm(_Injectharm *c, int slots)
{
  int j;
  if (c->pertype != PERTYPE_SPECIFIED)
    free_2d(c->periods, slots);
  free(c->periodinject);
  for (j = 0; j < slots; j++) {
    free(c->harm_amp[j]);
    free(c->harm_phase[j]);
    if (c->Nsubharm > 0) {
      free(c->subharm_amp[j]);
      free(c->subharm_phase[j]);
    }
  }
  free(c->harm_amp);
  free(c->harm_phase);
  free(c->subharm_amp);
  free(c->subharm_phase);
  free(c->harm_amptype);
  free(c->harm_amprel);
  free(c->harm_ampfix);
  free(c->harm_ampfix_source);
  free(c->harm_ampfix_var);
  free(c->harm_ampfix_expr);
  free(c->harm_ampspec);
  free(c->harm_minamp);
  free(c->harm_maxamp);
  free(c->harm_phasetype);
  free(c->harm_phaserel);
  free(c->harm_phasefix);
  free(c->harm_phasefix_source);
  free(c->harm_phasefix_var);
  free(c->harm_phasefix_expr);
  free(c->harm_phasespec);
  if (c->Nsubharm > 0) {
    free(c->subharm_amptype);
    free(c->subharm_amprel);
    free(c->subharm_ampfix);
    free(c->subharm_ampspec);
    free(c->subharm_minamp);
    free(c->subharm_maxamp);
    free(c->subharm_phasetype);
    free(c->subharm_phaserel);
    free(c->subharm_phasefix);
    free(c->subharm_ampfix_source);
    free(c->subharm_ampfix_var);
    free(c->subharm_ampfix_expr);
    free(c->subharm_phasefix_source);
    free(c->subharm_phasefix_var);
    free(c->subharm_phasefix_expr);
    free(c->subharm_phasespec);
  }
  free(c);
}

/* --- Statistics / fitting commands.  Each allocates per-LC result arrays in
   InitCommands (1-D [slots], or 2-D [slots][*] freed with free_2d regardless
   of inner width), plus a few parse-time arrays noted inline.  _Variable /
   _Expression / OutColumn members and list-registered arrays are owned
   elsewhere and are not freed here. --- */
static void free_chi2_nobin(_Chi2_NoBin *c)
{ free(c->chi2val); free(c->wtave); free(c); }

static void free_chi2_bin(_Chi2_Bin *c, int slots)
{ free_2d(c->chi2binvals, slots); free_2d(c->wtavebin, slots); free(c); }

static void free_changeerror(_Changeerror *c)
{ free(c->rmsval); free(c->ave); free(c->ngood); free(c); }

static void free_rms_nobin(_RMS_NoBin *c)
{ free(c->rmsval); free(c->ave); free(c->rmsthy); free(c->ngood); free(c); }

static void free_rms_bin(_RMS_Bin *c, int slots)
{ free_2d(c->rmsbinvals, slots); free_2d(c->rmsthybin, slots); free(c); }

static void free_jstet(_Jstet *c)
{ free(c->jst); free(c->kur); free(c->lst); free(c); }

static void free_percentileratios(_Percentileratios *c, int slots)
{
  free(c->medmeddev_over_stddev);
  free_2d(c->amp, slots);
  free_2d(c->asym, slots);
  free(c->plow);   /* parse-allocated (Npairs entries) */
  free(c->phigh);
  free(c);
}

static void free_beyondnsigma(_BeyondNsigma *c, int slots)
{
  free_2d(c->frac_above, slots);
  free_2d(c->frac_below, slots);
  free(c->Nvalues);  /* parse-allocated (NN entries) */
  free(c);
}

static void free_slopestats(_Slopestats *c, int slots)
{
  free_2d(c->median_abs_dmdt, slots);
  free_2d(c->max_abs_dmdt, slots);
  free_2d(c->mad_dmdt, slots);
  free_2d(c->frac_above, slots);
  free_2d(c->frac_below, slots);
  free(c->thresholds);  /* always allocated at parse */
  free(c->bintimes);    /* NULL-initialised unless binning was requested */
  free(c);
}

static void free_codym(_CodyM *c)
{
  free(c->M); free(c->d10); free(c->dmed); free(c->sigma_d); free(c->Npoints);
  free(c);
}

/* period[slots][1] is command-owned for every pertype except PERTYPE_SPECIFIED
   (list mode, registry-owned).  fixedperiod_var/_expr and linkedcolumn are
   machinery-owned. */
static void free_codyq(_CodyQ *c, int slots)
{
  if (c->pertype != PERTYPE_SPECIFIED)
    free_2d(c->period, slots);
  free(c->Q); free(c->RMS_raw); free(c->RMS_resid); free(c->Sigma); free(c->Npoints);
  free(c);
}

static void free_runlength(_Runlength *c)
{
  free(c->above_maxlen);   free(c->above_nruns);   free(c->above_meanlen);
  free(c->below_maxlen);   free(c->below_nruns);   free(c->below_meanlen);
  free(c->outhigh_maxlen); free(c->outhigh_nruns); free(c->outhigh_meanlen);
  free(c->outlow_maxlen);  free(c->outlow_nruns);  free(c->outlow_meanlen);
  free(c->medval); free(c->madval); free(c->kval);
  free(c);
}

static void free_structurefunction(_StructureFunction *c, int slots)
{
  if (c->do_fit_drw) {
    free(c->sigma_long); free(c->tau); free(c->chi2);
    free(c->dof); free(c->converged);
  }
  if (c->do_report_in_table) {
    free_2d(c->report_dt, slots);
    free_2d(c->report_sf, slots);
    free_2d(c->report_sigma_sf, slots);
    free_2d(c->report_npairs, slots);
  }
  free(c->user_edges);    /* NULL-initialised unless SF_BINS_EDGES */
  free(c->report_edges);  /* NULL-initialised unless do_report_in_table */
  free(c);
}

static void free_drwfit(_DRWFit *c)
{
  free(c->sigma_long); free(c->tau); free(c->mu); free(c->lnL);
  free(c->dlnL_noise); free(c->dlnL_inf); free(c->converged);
  free(c->modelvarname);  /* NULL-initialised unless the modelvar keyword was given */
  free(c);
}

/* -BLS: the largest teardown.  Faithfully mirrors the CNUM_BLS allocation in
   InitCommands plus the run-time u/v row and p-vector allocations.  Grouped
   so the double and int 2-D peak arrays (Npeak rows each) are freed
   uniformly. */
static void free_bls(ProgramData *p, _Bls *b, int slots)
{
  int j;
  size_t k;

  /* Peak arrays allocated unconditionally (one Npeak-row per slot). */
  double **dd[] = { b->bper, b->bt0, b->bpow, b->sde, b->snval, b->depth,
    b->qtran, b->chisqrplus, b->fraconenight, b->i1_ph, b->i2_ph, b->rednoise,
    b->whitenoise, b->sigtopink, b->qingress, b->OOTmag };
  int **ii[] = { b->i1, b->i2, b->nt, b->Nt, b->Nbefore, b->Nafter };
  for (k = 0; k < sizeof(dd)/sizeof(dd[0]); k++) {
    for (j = 0; j < slots; j++) free(dd[k][j]);
    free(dd[k]);
  }
  for (k = 0; k < sizeof(ii)/sizeof(ii[0]); k++) {
    for (j = 0; j < slots; j++) free(ii[k][j]);
    free(ii[k]);
  }

  /* u/v rows are grown at run time, guarded by sizeuv[j] (0 == never used). */
  for (j = 0; j < slots; j++) {
    if (b->sizeuv[j]) { free(b->u[j]); free(b->v[j]); }
  }
  free(b->u);
  free(b->v);

  /* Plain per-slot arrays (no rows). */
  free(b->sizeuv);
  free(b->nf2);
  free(b->fmin);
  free(b->chisqrminus);
  free(b->bperpos);
  free(b->meanmagval);
  free(b->nf_val);
  free(b->df_val);
  free(b->A_val);
  free(b->subsample_val);
  free(b->nbins_val);
  free(b->minper_val);
  free(b->maxper_val);

  if (b->rflag == 1 || b->rflag == 2) {
    free(b->rmin_val);
    free(b->rmax_val);
    if (b->rflag == 2) {
      free(b->rho_val);
      free(b->minexpdurfrac_val);
      free(b->maxexpdurfrac_val);
    }
  } else {
    free(b->qmin_val);
    free(b->qmax_val);
  }

  if (b->extraparams) {
    double **ed[] = { b->srsum, b->ressig, b->dipsig, b->srshift, b->srsig,
      b->snrextra, b->dsp, b->dspg, b->freqlow, b->freqhigh, b->logprob,
      b->peakarea, b->peakmean, b->peakdev, b->lomblog, b->gezadsp, b->ootsig,
      b->trsig, b->ootdftf, b->ootdfta, b->binsignaltonoise, b->maxphasegap,
      b->depth1_2tran, b->depth2_2tran, b->delchi2_2tran, b->sr_sec,
      b->srsum_sec, b->q_sec, b->epoch_sec, b->H_sec, b->L_sec, b->depth_sec,
      b->sigtopink_sec, b->deltachi2transit_sec, b->binsignaltonoise_sec,
      b->phaseoffset_sec, b->harmmean, b->fundA, b->fundB, b->harmA, b->harmB,
      b->harmamp, b->harmdeltachi2 };
    int **ei[] = { b->ntv, b->nt_sec, b->Nt_sec };
    for (k = 0; k < sizeof(ed)/sizeof(ed[0]); k++) {
      for (j = 0; j < slots; j++) free(ed[k][j]);
      free(ed[k]);
    }
    for (k = 0; k < sizeof(ei)/sizeof(ei[0]); k++) {
      for (j = 0; j < slots; j++) free(ei[k][j]);
      free(ei[k]);
    }
  }

  if (b->domedfiltsn) {
    double **md[] = { b->medfiltsn, b->medfiltpeakheight, b->medfiltlocalmean,
      b->medfiltnoise };
    for (k = 0; k < sizeof(md)/sizeof(md[0]); k++) {
      for (j = 0; j < slots; j++) free(md[k][j]);
      free(md[k]);
    }
  }

#ifdef PARALLEL
  {
    int nt = p->Nproc_allow;
    for (j = 0; j < nt; j++)
      if (b->sizepvec[j]) free(b->p[j]);
    free(b->p);
    free(b->sizepvec);
  }
#else
  (void) p;
  if (b->sizepvec) free(b->p);
#endif

  free(b);
}

/* -savelc / -copylc / -restricttimes persist light-curve data through a
   _Savelc buffer.  Its 21 per-slot arrays are malloc'd in InitCommands (and
   the row-pointer arrays NULL-initialised there); the second/third dimensions
   are populated at run time (dosavelc / restricttimes.c) under these rules:
     - the numeric arrays dblterms/iterms/lterms/shterms/fterms/cterms each
       hold N{type}terms[j] row pointers; a row is a vector of length
       sizevecs[j] and is allocated only once sizevecs[j] > 0 (a save with
       NJD>0 occurred), so rows are freed only then.  The outer row-pointer
       array is NULL unless N{type}terms[j] > 0.
     - sterms[j] holds sizesvecs[j] row pointers (one per stored JD point),
       each a buffer of Nsterms[j] bytes; the outer array is NULL unless
       Nsterms[j] > 0.
     - stringid_idx[j] is a single vector, NULL unless populated.
   This frees everything the _Savelc owns but NOT the struct itself: the struct
   is shared via an alias for -copylc (c->Savelc == c->CopyLC->s), so the caller
   frees it exactly once. */
static void free_savelc_arrays(_Savelc *s, int slots)
{
  int j, i;
  if (s == NULL) return;
  for (j = 0; j < slots; j++) {
    if (s->dblterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Ndblterms[j]; i++) free(s->dblterms[j][i]);
      free(s->dblterms[j]);
    }
    if (s->iterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Niterms[j]; i++) free(s->iterms[j][i]);
      free(s->iterms[j]);
    }
    if (s->lterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Nlterms[j]; i++) free(s->lterms[j][i]);
      free(s->lterms[j]);
    }
    if (s->shterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Nshterms[j]; i++) free(s->shterms[j][i]);
      free(s->shterms[j]);
    }
    if (s->fterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Nfterms[j]; i++) free(s->fterms[j][i]);
      free(s->fterms[j]);
    }
    if (s->cterms[j]) {
      if (s->sizevecs[j] > 0)
        for (i = 0; i < s->Ncterms[j]; i++) free(s->cterms[j][i]);
      free(s->cterms[j]);
    }
    if (s->sterms[j]) {
      for (i = 0; i < s->sizesvecs[j]; i++) free(s->sterms[j][i]);
      free(s->sterms[j]);
    }
    if (s->stringid_idx[j]) free(s->stringid_idx[j]);
  }
  free(s->NJD);
  free(s->lclistindx);
  free(s->dblterms);
  free(s->sterms);
  free(s->iterms);
  free(s->lterms);
  free(s->shterms);
  free(s->fterms);
  free(s->cterms);
  free(s->Nshterms);
  free(s->Nlterms);
  free(s->Niterms);
  free(s->Nfterms);
  free(s->Ncterms);
  free(s->stringid_idx);
  free(s->sizestringid_idxvecs);
  free(s->sizevecs);
  free(s->sizesvecs);
  free(s->Ndblterms);
  free(s->Nsterms);
  free(s->runyet);
}

/* -copylc also keeps a _SaveListData of the per-light-curve (inlist/outcolumn)
   scalars.  The outer per-slot arrays are malloc'd in InitCommands; each
   per-slot vector *terms[j] is malloc'd in dosavelistdata() only once that slot
   has run (runyet[j]) AND the corresponding count N{type}terms[j] > 0.  The row
   pointers are NOT NULL-initialised, so both conditions must hold to free. */
static void free_savelistdata(_SaveListData *s, int slots)
{
  int j;
  if (s == NULL) return;
  for (j = 0; j < slots; j++) {
    if (s->runyet[j]) {
      if (s->Ndblterms[j] > 0) free(s->dblterms[j]);
      if (s->Nsterms[j]   > 0) free(s->sterms[j]);
      if (s->Niterms[j]   > 0) free(s->iterms[j]);
      if (s->Nlterms[j]   > 0) free(s->lterms[j]);
      if (s->Nshterms[j]  > 0) free(s->shterms[j]);
      if (s->Nfterms[j]   > 0) free(s->fterms[j]);
      if (s->Ncterms[j]   > 0) free(s->cterms[j]);
    }
  }
  free(s->lclistindx);
  free(s->runyet);
  free(s->Ndblterms);
  free(s->Nsterms);
  free(s->Nshterms);
  free(s->Nlterms);
  free(s->Niterms);
  free(s->Nfterms);
  free(s->Ncterms);
  free(s->dblterms);
  free(s->sterms);
  free(s->iterms);
  free(s->lterms);
  free(s->shterms);
  free(s->fterms);
  free(s->cterms);
  free(s);
}

/* -restricttimes.  minJD/maxJD are InitCommands-malloc'd only for the JDrange
   type and only when the corresponding side is not registry-owned (list =>
   PERTYPE_SPECIFIED).  The JDlist/imagelist/expr payloads and the markrestrict
   variable name are parse-time heap.  The nested _Savelc (saveexcludedpoints)
   is owned here.  The *_linkedcolumn OutColumns, min/maxJDexpr/restrictexpr
   _Expressions, and markvar _Variable are machinery-owned and NOT freed. */
static void free_restricttimes(_RestrictTimes *c, int slots)
{
  if (c->restricttype == VARTOOLS_RESTRICTTIMES_JDRANGE) {
    if (c->minJDtype != PERTYPE_SPECIFIED) free(c->minJD);
    if (c->maxJDtype != PERTYPE_SPECIFIED) free(c->maxJD);
    if (c->minJDtype == PERTYPE_EXPR) free(c->minJDexprstring);
    if (c->maxJDtype == PERTYPE_EXPR) free(c->maxJDexprstring);
  } else if (c->restricttype == VARTOOLS_RESTRICTTIMES_JDLIST) {
    free(c->JD_restrictlist);
  } else if (c->restricttype == VARTOOLS_RESTRICTTIMES_IMAGELIST) {
    int k;
    for (k = 0; k < c->N_restrictlist; k++) free(c->image_restrictlist[k]);
    free(c->image_restrictlist);
    free(c->image_restrictlist_indx);
  } else if (c->restricttype == VARTOOLS_RESTRICTTIMES_EXPR) {
    free(c->restrictexprstring);
  }
  if (c->markvarname) free(c->markvarname);  /* NULL-initialised in parser */
  if (c->saveexcludedpoints) {
    free_savelc_arrays(c->s, slots);
    free(c->s);
  }
  free(c);
}

/* -wwz: the 13 max and med per-LC result arrays are registered as scalar data
   and freed centrally by FreeScalarData (pipeline_api.c), not here.  The only
   command-owned heap is the struct plus the four output dir/format strings,
   allocated together only when outfulltransform / outmaxtransform is set (they
   are not NULL-initialised otherwise, so gate on the flags).  The VT_PARAM
   companions and maskvar are machinery-owned. */
static void free_wwz(_WWZ *c)
{
  if (c->outfulltransform) {
    free(c->outfulltransform_dir);
    free(c->outfulltransform_format);
  }
  if (c->outmaxtransform) {
    free(c->outmaxtransform_dir);
    free(c->outmaxtransform_format);
  }
  free(c);
}

/* -BLSFixDurTc: peak arrays (one Npeak-row per slot) and the plain per-slot
   arrays come from InitCommands unconditionally; i1/i2/i1_ph/i2_ph are unused
   leftover struct fields here and are NOT allocated, so they are left alone.
   u/v rows are grown at run time guarded by sizeuv[j] (0 == never used).  The
   input{dur,TC,depth,qgress} arrays are command-owned only when their type is
   not PERTYPE_SPECIFIED (SPECIFIED => registry-owned); depth/qgress exist only
   with fixdepth.  medfilt arrays exist only with domedfiltsn.  The non-parallel
   periodogram scratch p is NULL-init'd at parse, realloc-grown at run time.
   nf/minper/maxper VT_PARAM companions, the fix*_var/_expr/_linkedcolumn fields
   and maskvar are machinery-owned; outdir/suffix/model* are fixed char[]. */
static void free_bls_fix_dur_tc(ProgramData *p, _BlsFixDurTc *b, int slots)
{
  int j;
  size_t k;
  double **dd[] = { b->bper, b->bt0, b->bpow, b->sde, b->snval, b->depth,
    b->qtran, b->chisqrplus, b->fraconenight, b->rednoise, b->whitenoise,
    b->sigtopink, b->qingress, b->OOTmag };
  int **ii[] = { b->nt, b->Nt, b->Nbefore, b->Nafter };
  for (k = 0; k < sizeof(dd)/sizeof(dd[0]); k++) {
    for (j = 0; j < slots; j++) free(dd[k][j]);
    free(dd[k]);
  }
  for (k = 0; k < sizeof(ii)/sizeof(ii[0]); k++) {
    for (j = 0; j < slots; j++) free(ii[k][j]);
    free(ii[k]);
  }
  for (j = 0; j < slots; j++) {
    if (b->sizeuv[j]) { free(b->u[j]); free(b->v[j]); }
  }
  free(b->u);
  free(b->v);
  free(b->sizeuv);
  free(b->nf2);
  free(b->fmin);
  free(b->chisqrminus);
  free(b->bperpos);
  free(b->meanmagval);
  if (b->durtype != PERTYPE_SPECIFIED) free(b->inputdur);
  if (b->TCtype != PERTYPE_SPECIFIED) free(b->inputTC);
  if (b->fixdepth) {
    if (b->depthtype != PERTYPE_SPECIFIED) free(b->inputdepth);
    if (b->qgresstype != PERTYPE_SPECIFIED) free(b->inputqgress);
  }
  if (b->domedfiltsn) {
    double **md[] = { b->medfiltsn, b->medfiltpeakheight, b->medfiltlocalmean,
      b->medfiltnoise };
    for (k = 0; k < sizeof(md)/sizeof(md[0]); k++) {
      for (j = 0; j < slots; j++) free(md[k][j]);
      free(md[k]);
    }
  }
#ifdef PARALLEL
  {
    int nt = p->Nproc_allow;
    for (j = 0; j < nt; j++)
      if (b->size_p[j]) free(b->p[j]);
    free(b->p);
    free(b->size_p);
  }
#else
  (void) p;
  free(b->p);
#endif
  free(b);
}

/* -BLSFixPerDurTc: all result arrays are plain per-slot double and int arrays
   allocated unconditionally in InitCommands (no peak dimension here).  u/v rows
   are grown
   at run time guarded by sizeuv[j].  input{per,dur,TC,depth,qgress} are command-
   owned only when the corresponding type is not PERTYPE_SPECIFIED; depth/qgress
   exist only with fixdepth.  fix*_var/_expr/_linkedcolumn and maskvar are
   machinery-owned; model* name buffers are fixed char[]. */
static void free_bls_fix_per_dur_tc(_BlsFixPerDurTc *b, int slots)
{
  int j;
  for (j = 0; j < slots; j++) {
    if (b->sizeuv[j]) { free(b->u[j]); free(b->v[j]); }
  }
  free(b->u);
  free(b->v);
  free(b->sizeuv);
  free(b->depth);
  free(b->qtran);
  free(b->chisqrplus);
  free(b->meanmagval);
  free(b->fraconenight);
  free(b->nt);
  free(b->Nt);
  free(b->Nbefore);
  free(b->Nafter);
  free(b->rednoise);
  free(b->whitenoise);
  free(b->sigtopink);
  free(b->qingress);
  free(b->OOTmag);
  if (b->pertype != PERTYPE_SPECIFIED) free(b->inputper);
  if (b->durtype != PERTYPE_SPECIFIED) free(b->inputdur);
  if (b->TCtype != PERTYPE_SPECIFIED) free(b->inputTC);
  if (b->fixdepth) {
    if (b->depthtype != PERTYPE_SPECIFIED) free(b->inputdepth);
    if (b->qgresstype != PERTYPE_SPECIFIED) free(b->inputqgress);
  }
  free(b);
}

/* -MandelAgolTransit: all the per-LC parameter/result arrays below are
   allocated unconditionally in InitCommands (none is registry-owned);
   ldcoeffs is a [slots][4] 2-D array.  The P0/T00/... VT_PARAM companions,
   the ldcoeffs0 var/expr elements and modelvar are machinery-owned; the
   modeloutdir/modelsuffix/RV/ophcurve/ojdcurve name buffers are fixed char[].
   modelvarname is NULL-initialised at parse, malloc'd only with "modelvar". */
static void free_mandelagoltransit(_MandelAgolTransit *c, int slots)
{
  int j;
  free(c->period);
  free(c->T0);
  free(c->r);
  free(c->a);
  free(c->sin_i);
  free(c->inc);
  free(c->bimpact);
  free(c->e);
  free(c->omega);
  free(c->K);
  free(c->gamma);
  free(c->mconst);
  for (j = 0; j < slots; j++)
    free(c->ldcoeffs[j]);
  free(c->ldcoeffs);
  free(c->chisq);
  if (c->modelvarname) free(c->modelvarname);
  free(c);
}

/* -SoftenedTransit: period/T0/eta/cval/delta/mconst/chisq are per-LC arrays
   from InitCommands (period is command-owned there, addcolumn only references
   its address).  per_harm_spec is registry-owned (RegisterDataFromInputList).
   The killharm work arrays (subharm/harm A/B plus fund A/B and per_harm_out)
   exist only when dokillharm; subharm/harm are [slots][nsubharm|nharm] 2-D. */
static void free_softenedtransit(_SoftenedTransit *c, int slots)
{
  int j;
  free(c->period);
  free(c->T0);
  free(c->eta);
  free(c->cval);
  free(c->delta);
  free(c->mconst);
  free(c->chisq);
  if (c->dokillharm) {
    for (j = 0; j < slots; j++) {
      free(c->subharmA[j]);
      free(c->subharmB[j]);
      free(c->harmA[j]);
      free(c->harmB[j]);
    }
    free(c->subharmA);
    free(c->subharmB);
    free(c->harmA);
    free(c->harmB);
    free(c->fundA);
    free(c->fundB);
    free(c->per_harm_out);
  }
  free(c);
}

/* -Starspot: a/b/chi/inclination/alpha/psi0/mconst/chisq are per-LC arrays
   allocated unconditionally in InitCommands.  period is a [slots][1] 2-D array
   allocated there only when pertype != PERTYPE_SPECIFIED; in list mode it is
   registry-owned (RegisterDataFromInputList).  The a0/b0/... VT_PARAM
   companions, fixedperiod_var/_expr and linkedcolumn are machinery-owned;
   modeloutdir/modelsuffix are fixed char[]. */
static void free_starspot(_Starspot *c, int slots)
{
  if (c->pertype != PERTYPE_SPECIFIED)
    free_2d(c->period, slots);
  free(c->a);
  free(c->b);
  free(c->chi);
  free(c->inclination);
  free(c->alpha);
  free(c->psi0);
  free(c->mconst);
  free(c->chisq);
  free(c);
}

/* -MicroLens: f0/f1/u0/t0/tmax/chi2_ are per-LC result arrays allocated
   unconditionally in InitCommands.  The f00/f10/u00/t00/tmax0 double** source
   arrays are registry-owned (RegisterDataFromInputList, only in column mode)
   and left alone; the *_var/*_expr and *_linkedcolumn fields are
   machinery-owned; modeloutdir/modelsuffix are fixed char[]. */
static void free_microlens(_MicroLens *c)
{
  free(c->f0);
  free(c->f1);
  free(c->u0);
  free(c->t0);
  free(c->tmax);
  free(c->chi2_);
  free(c);
}

/* -TFA: the bulk of the struct heap is allocated in initialize_tfa (called
   from InitCommands) plus ave_out/rms_out there, but ONLY when the pipeline
   actually processes light curves, i.e. the same guard used at init:
   !headeronly && !inputlistformat && !showinputlcformat.  The Command struct
   is not zero-initialised, so the fields are only valid under that guard --
   mirror it exactly rather than testing pointers.  The thread-replicated
   matrices (Njd_mout, m_out, u2/v2/w2/a/b) are sized Nthreads (Nproc_allow
   under PARALLEL, else 1), NOT slots, so they use their own count like
   free_bls.  u has Njd+Ntrend_priors rows; v has Ntrends rows; trends has Njd
   rows; trend_names has Ntrends rows.  lcx/lcy are registry-owned
   (RegisterDataFromInputList) and the *_var fields machinery-owned -- left
   alone.  fitmaskvarname/outputfitmaskvarname are NULL-initialised at parse
   and freed if set, independent of the init guard. */
static void free_tfa(ProgramData *p, _TFA *c, int slots)
{
  int i, j;
  int nt;
#ifdef PARALLEL
  nt = p->Nproc_allow;
#else
  nt = 1;
  (void) slots;
#endif
  if (!p->headeronly && !p->inputlistformat && !p->showinputlcformat) {
    if (p->matchstringid) {
      for (i = 0; i < c->Njd; i++) free(c->stringid[i]);
      free(c->stringid);
      free(c->stringid_idx);
    } else {
      free(c->JD);
    }
    free(c->Njd_mout);
    for (i = 0; i < nt; i++) free(c->m_out[i]);
    free(c->m_out);
    for (i = 0; i < c->Njd; i++) free(c->trends[i]);
    free(c->trends);
    free(c->trendx);
    free(c->trendy);
    for (i = 0; i < c->Ntrends; i++) free(c->trend_names[i]);
    free(c->trend_names);
    if (c->use_trend_coeff_priors) {
      free(c->trend_prior_means);
      free(c->trend_prior_stds);
      free(c->is_trend_prior);
    }
    for (i = 0; i < c->Njd + c->Ntrend_priors; i++) free(c->u[i]);
    free(c->u);
    for (i = 0; i < c->Ntrends; i++) free(c->v[i]);
    free(c->v);
    free(c->w1);
    for (i = 0; i < nt; i++) {
      for (j = 0; j < c->Njd + c->Ntrend_priors; j++) free(c->u2[i][j]);
      free(c->u2[i]);
      for (j = 0; j < c->Ntrends; j++) free(c->v2[i][j]);
      free(c->v2[i]);
      free(c->w2[i]);
      free(c->a[i]);
      free(c->b[i]);
    }
    free(c->u2);
    free(c->v2);
    free(c->w2);
    free(c->a);
    free(c->b);
    free(c->ave_out);
    free(c->rms_out);
  }
  if (c->fitmaskvarname) free(c->fitmaskvarname);
  if (c->outputfitmaskvarname) free(c->outputfitmaskvarname);
  free(c);
}

/* -SYSREM: an ensemble command (forces readallflag, so slots == the numlcs
   passed to initialize_sysrem).  initialize_sysrem (from InitCommands, under
   the usual !headeronly && !inputlistformat && !showinputlcformat guard)
   allocates JD/stringid, the airmass and color trend matrices, and the
   per-LC mag_ave/rms_out/final_colors/initial_colors rows.  Row counts:
   initial_X has Nsysrem_airmass rows of Njd; final_X has Nsysrem_total rows
   of Njd; final_colors has Nsysrem_total rows of numlcs (==slots);
   initial_colors has Nsysrem_color rows of numlcs.  The final_colors ROW
   POINTER array is allocated at parse time (always present if the command
   parsed) while its rows are init-time, so the array is freed unconditionally
   but its rows only under the init guard.  initial_colors_readin is
   registry-owned (RegisterDataFromInputList, color terms only) -- left
   alone. */
static void free_sysrem(ProgramData *p, _Sysrem *c, int slots)
{
  int i;
  if (!p->headeronly && !p->inputlistformat && !p->showinputlcformat) {
    if (p->matchstringid) {
      for (i = 0; i < c->Njd; i++) free(c->stringid[i]);
      free(c->stringid);
      free(c->stringid_idx);
    } else {
      free(c->JD);
    }
    for (i = 0; i < c->Nsysrem_airmass; i++) free(c->initial_X[i]);
    if (c->Nsysrem_airmass > 0) free(c->initial_X);
    for (i = 0; i < c->Nsysrem_total; i++) {
      free(c->final_X[i]);
      free(c->final_colors[i]);
    }
    free(c->final_X);
    for (i = 0; i < c->Nsysrem_color; i++) free(c->initial_colors[i]);
    if (c->Nsysrem_color > 0) free(c->initial_colors);
    free(c->mag_ave);
    free(c->rms_out);
  }
  free(c->final_colors);
  free(c);
}

/* -TFA_SR: signal-reconstruction TFA, per-LC (registers lcx/lcy from the
   input list, so it only runs in list mode; like -TFA it is not reachable
   through the single-LC library harness).  initialize_tfa_sr (from
   InitCommands, under !headeronly && !inputlistformat && !showinputlcformat)
   allocates the trend grid, SVD matrices, per-thread work vectors and, when
   requested, the binning / harmonic / external-decorrelation structures.
   Thread-replicated arrays are sized Nthreads (Nproc_allow under PARALLEL,
   else 1) and use nt, NOT slots (a co-running ensemble command can set
   readallflag, making slots == Nlcs while these stay Nthreads).  Per-LC
   arrays allocated with InitCommands' Nlcs (signalfilenames, periods,
   ave_out/rms_out) equal slots.  Row counts: trends has Njd rows of Ntrends;
   u has Njd rows of Ntfatot; v has Ntfatot rows of Ntfatot; the decorr
   matrices use Njd/Ndecorr.  m_out/signal/signal_bin_ids/inputsignal rows and
   harmterm (Njd_mout[i] rows) may be realloc-grown at run time, so free by
   the current per-thread Njd_mout.  lcx/lcy and lcdecorr_terms_in[k] rows are
   registry-owned; the lcdecorr_terms_in outer array and decorr_lc_order/
   decorr_lc_columns are parse-time command-owned; fitmask names are
   NULL-initialised at parse. */
static void free_tfa_sr(ProgramData *p, _TFA_SR *c, int slots)
{
  int i, j;
  int nt;
#ifdef PARALLEL
  nt = p->Nproc_allow;
#else
  nt = 1;
#endif
  if (!p->headeronly && !p->inputlistformat && !p->showinputlcformat) {
    if (c->use_bin) {
      for (i = 0; i < nt; i++) {
        free(c->signal_bin[i]);
        free(c->signal_bin_N[i]);
      }
      free(c->signal_bin);
      free(c->signal_bin_N);
    }
    if (!c->use_bin && !c->use_harm) {
      for (i = 0; i < slots; i++) free(c->signalfilenames[i]);
      free(c->signalfilenames);
    }
    if (p->matchstringid) {
      for (i = 0; i < c->Njd; i++) free(c->stringid[i]);
      free(c->stringid);
      free(c->stringid_idx);
      if (c->use_harm) free(c->JD);
    } else {
      free(c->JD);
    }
    free(c->Njd_mout);
    for (i = 0; i < nt; i++) {
      free(c->m_out[i]);
      free(c->signal[i]);
      free(c->signal_bin_ids[i]);
      free(c->inputsignal[i]);
    }
    free(c->m_out);
    free(c->signal);
    free(c->signal_bin_ids);
    free(c->inputsignal);
    if (c->use_harm) {
      for (i = 0; i < nt; i++) {
        for (j = 0; j < c->Njd_mout[i]; j++) free(c->harmterm[i][j]);
        free(c->harmterm[i]);
      }
      free(c->harmterm);
    }
    for (i = 0; i < c->Njd; i++) free(c->trends[i]);
    free(c->trends);
    free(c->trendx);
    free(c->trendy);
    for (i = 0; i < c->Ntrends; i++) free(c->trend_names[i]);
    free(c->trend_names);
    if (c->decorrflag) {
      for (i = 0; i < nt; i++) {
        for (j = 0; j < c->Njd; j++) {
          free(c->decorr_trends[i][j]);
          free(c->u_decorr[i][j]);
        }
        for (j = 0; j < c->Ndecorr; j++) free(c->v_decorr[i][j]);
        free(c->decorr_trends[i]);
        free(c->u_decorr[i]);
        free(c->v_decorr[i]);
        free(c->w1_decorr[i]);
        free(c->a_decorr[i]);
      }
      free(c->decorr_trends);
      free(c->u_decorr);
      free(c->v_decorr);
      free(c->w1_decorr);
      free(c->a_decorr);
    }
    for (i = 0; i < c->Njd; i++) free(c->u[i]);
    free(c->u);
    for (i = 0; i < c->Ntfatot; i++) free(c->v[i]);
    free(c->v);
    free(c->w1);
    for (i = 0; i < nt; i++) {
      for (j = 0; j < c->Njd; j++) free(c->u2[i][j]);
      for (j = 0; j < c->Ntfatot; j++) free(c->v2[i][j]);
      free(c->u2[i]);
      free(c->v2[i]);
      free(c->w2[i]);
      free(c->a[i]);
      free(c->b[i]);
      free(c->bstore[i]);
    }
    free(c->u2);
    free(c->v2);
    free(c->w2);
    free(c->a);
    free(c->b);
    free(c->bstore);
    free(c->ave_out);
    free(c->rms_out);
    if ((c->use_bin || c->use_harm) && c->use_period &&
        c->pertype != PERTYPE_SPECIFIED && c->pertype != PERTYPE_FIX) {
      for (i = 0; i < slots; i++) free(c->periods[i]);
      free(c->periods);
    }
  }
  if (c->decorrflag && c->decorr_Nlcterms > 0) {
    free(c->lcdecorr_terms_in);
    free(c->decorr_lc_order);
    free(c->decorr_lc_columns);
  }
  if (c->fitmaskvarname) free(c->fitmaskvarname);
  if (c->outputfitmaskvarname) free(c->outputfitmaskvarname);
  free(c);
}

/* -linfit: parse-time strings functionstring/paramliststring/outfile_extension/
   outfilename_format are always allocated; modelvarname/maskvarname are
   NULL-initialised so freed when set; outdir is allocated ONLY when omodel
   (and is NOT NULL-initialised), so it is gated on omodel, not a NULL test.
   paramnames is Nparams strings plus its array.  The params[] (_Variable*) and
   expressions[] (_Expression*) element pointers are machinery-owned (the
   DefinedVariables registry and the analytic engine) -- only their arrays are
   command-owned.  chi2out is ScalarData-registered and reclaimed centrally by
   FreeScalarData; modelvar/maskvar/constantexpression are machinery-owned.
   param_outvals/param_uncertainties (slots rows of Nparams) and numrej/iternum
   (slots) are the InitCommands per-LC arrays. */
static void free_linfit(_Linfit *c, int slots)
{
  int j;
  free(c->functionstring);
  free(c->paramliststring);
  free(c->outfile_extension);
  free(c->outfilename_format);
  if (c->modelvarname) free(c->modelvarname);
  if (c->maskvarname) free(c->maskvarname);
  if (c->omodel) free(c->outdir);
  for (j = 0; j < c->Nparams; j++) free(c->paramnames[j]);
  free(c->paramnames);
  free(c->params);
  free(c->expressions);
  for (j = 0; j < slots; j++) {
    free(c->param_outvals[j]);
    free(c->param_uncertainties[j]);
  }
  free(c->param_outvals);
  free(c->param_uncertainties);
  free(c->numrej);
  free(c->iternum);
  free(c);
}

static void free_nested_linfit(_Linfit *c)
{
  /* Teardown for the _Linfit nested inside a "-nonlinfit ... linfit ..."
     command.  Unlike a standalone -linfit (see free_linfit), the per-LC
     output arrays param_outvals/param_uncertainties/numrej/iternum and
     chi2out here are RegisterScalarData'd by InitNonlinfit, so they are
     released by FreeScalarData and must NOT be freed here.  Only the
     parse-time heap (ParseLinfitCommand) and the InitLinfit-created
     expression/param arrays are owned here.  The nested linfit always
     goes through the same ParseLinfitCommand path, so outfile_extension
     and outfilename_format are always allocated (mirrors free_linfit). */
  int j;
  free(c->functionstring);
  free(c->paramliststring);
  free(c->outfile_extension);
  free(c->outfilename_format);
  if (c->modelvarname) free(c->modelvarname);
  if (c->maskvarname) free(c->maskvarname);
  if (c->omodel) free(c->outdir);
  for (j = 0; j < c->Nparams; j++) free(c->paramnames[j]);
  free(c->paramnames);
  free(c->params);
  free(c->expressions);
  free(c);
}

static void free_nonlinfit(ProgramData *p, _Nonlinfit *c, int slots)
{
  int j, k;
  /* The output arrays registered by InitNonlinfit
     (param_outvals/param_uncertainties/chi2out/amoeba_isconverged/
     mcmc_statsout, plus the nested linfit's param_outvals/
     param_uncertainties/numrej/iternum/chi2out) are RegisterScalarData'd
     and released centrally by FreeScalarData -- do NOT free them here.
     The _Expression* fields (functionexpression, errorexpression,
     Corr_*_expr) and the _Variable* fields (params[], modelvar,
     Corr_*_var, maskvar) are machinery-owned -- free only the
     command-owned arrays that hold them, never the elements.
     InitCommands runs CompileAllExpressions unconditionally (never
     gated on headeronly), so the init-allocated arrays below are always
     present in the library teardown path -- no init guard needed. */

  /* Parse-time strings (ParseNonlinfitCommand). */
  free(c->functionstring);              /* always allocated */
  free(c->paramliststring);             /* always allocated */
  free(c->outfile_extension);           /* always allocated */
  if (c->priorliststring) free(c->priorliststring);
  if (c->constraintliststring) free(c->constraintliststring);
  if (c->modelvarname) free(c->modelvarname);
  if (c->outfilename_format) free(c->outfilename_format);
  if (c->errorstring) free(c->errorstring);
  if (c->maskvarname) free(c->maskvarname);
  if (c->omodel) free(c->outdir);

  /* Covariance option strings (only allocated when use_covar). */
  if (c->use_covar) {
    free(c->Corr_amp_varname);
    free(c->Corr_amp_exprstring);
    free(c->Corr_rho_varname);
    free(c->Corr_rho_exprstring);
    if (c->covar_type == VARTOOLS_COVARIANCE_KERNEL_MATERN) {
      free(c->Corr_nu_varname);
      free(c->Corr_nu_exprstring);
    }
  }

  /* Per-parameter name/init/err strings (always: Nparams >= 1). */
  for (j = 0; j < c->Nparams; j++) {
    free(c->paramnames[j]);
    free(c->paraminitstrings[j]);
    free(c->paramerrstrings[j]);
  }
  free(c->paramnames);
  free(c->paraminitstrings);
  free(c->paramerrstrings);
  free(c->params);                      /* _Variable* elements machinery-owned */

  /* Prior name/string arrays (only if a prior list was given). */
  if (c->priorliststring != NULL) {
    for (j = 0; j < c->Npriors; j++) {
      free(c->priorvarnames[j]);
      free(c->priorstrings[j]);
    }
    free(c->priorvarnames);
    free(c->priorstrings);
  }

  /* Constraint strings (allocated from a constraint list and/or the
     covariance-positivity constraints; both paths bump Nconstraints). */
  if (c->Nconstraints > 0) {
    for (j = 0; j < c->Nconstraints; j++)
      free(c->constraintstrings[j]);
    free(c->constraintstrings);
  }

  /* Expression arrays (InitNonlinfit; elements machinery-owned). */
  if (c->Nparams > 0) {
    free(c->paraminit_expressions);
    free(c->paramerr_expressions);
  }
  if (c->Npriors > 0) free(c->prior_expressions);
  if (c->Nconstraints > 0) free(c->constraint_expressions);

  /* MCMC-only fields. */
  if (c->fittype == VARTOOLS_NONLINFIT_FITTYPE_DEMCMC) {
    if (c->mcmc_outchains) free(c->mcmc_outchains_dir);
    if (c->mcmc_outchains_format) free(c->mcmc_outchains_format);
    if (c->N_mcmc_chain_statstot > 0) free(c->mcmc_chain_stats_expressions);
  }
  if (c->mcmc_chain_exprliststring != NULL) {
    for (j = 0; j < c->N_mcmc_chain_expressions; j++)
      free(c->mcmc_chain_expr_strings[j]);
    free(c->mcmc_chain_expr_strings);
    free(c->mcmc_chain_exprliststring);
  }
  if (c->mcmc_chain_statsliststring != NULL) {
    /* pctval is allocated only if a pct/wpct statistic appears; there is
       no persisted count, so reconstruct the allocation condition by
       scanning the parsed stat list. */
    int have_pct = 0;
    for (k = 0; k < c->N_mcmc_chain_stats; k++) {
      if (c->mcmc_statstocalc[k] == VARTOOLS_STATSTYPE_PERCENTILE ||
          c->mcmc_statstocalc[k] == VARTOOLS_STATSTYPE_PERCENTILE_WEIGHT) {
        have_pct = 1;
        break;
      }
    }
    if (have_pct) free(c->pctval);
    free(c->mcmc_statstocalc);
    free(c->mcmc_chain_statsliststring);
  }

  /* Covariance work matrices (InitCommands, sized `slots`, only when
     use_covar).  Per-slot nested contents are grown at run time by
     Nonlinfit_Initialize_DataCovarMat; Corr_sizemat[j] is the allocated
     row count (0 and the pointers NULL for slots never processed). */
  if (c->use_covar) {
    for (j = 0; j < slots; j++) {
      if (c->Corr_sizemat[j] > 0) {
        for (k = 0; k < c->Corr_sizemat[j]; k++) {
          free(c->Corr_mat1[j][k]);
          free(c->Corr_mat2[j][k]);
        }
        free(c->Corr_mat1[j]);
        free(c->Corr_mat2[j]);
        free(c->Corr_Nvec[j]);
      }
    }
    free(c->Corr_sizemat);
    free(c->Corr_mat1);
    free(c->Corr_mat2);
    free(c->Corr_Nvec);
    free(c->Corr_store_NJD);
  }

  /* Nested linear-fit sub-structure. */
  if (c->uselinfit) free_nested_linfit(c->linfit);

  free(c);
}

static void free_matchcommand(_MatchCommand *m)
{
  /* -match teardown (ParseMatchCommand + ParseMatchInputFormatString +
     InitMatchCommand).  inputfilenamelist is RegisterDataFromInputList'd
     (registry-owned) and matchvar/addvars[] are machinery-owned _Variable*
     -- free only the command-owned arrays, never those elements. */
  int k;
  if (m->inputfilename) free(m->inputfilename);     /* NULL-init */
  if (m->opencommand) free(m->opencommand);         /* NULL-init */
  if (m->matchcolumnvarname) free(m->matchcolumnvarname); /* NULL-init */
  free(m->skipchars);                               /* always allocated */
  if (m->delimtype == VARTOOLS_LC_DELIMTYPE_STRING) /* only then allocated */
    free(m->delimstring);
  if (m->getmatchcolumnfromheader)                  /* only then allocated */
    free(m->matchcolumn_header_name);

  /* Per-added-column arrays (allocated once Naddvars>=1; addcolumns is a
     required argument so Naddvars>=1 for any valid command). */
  if (m->Naddvars > 0) {
    for (k = 0; k < m->Naddvars; k++) {
      free(m->addvar_varnames[k]);
      free(m->addvar_formats[k]);
      if (m->addvar_incolumn_header_names[k])       /* per-element NULL-init */
        free(m->addvar_incolumn_header_names[k]);
    }
    free(m->addvars);                               /* _Variable* machinery-owned */
    free(m->addvar_varnames);
    free(m->addvar_columns);
    free(m->addvar_datatypes);
    free(m->addvar_formats);
    free(m->addvar_incolumn_header_names);
  }

  /* Global match-file data, read once by InitMatchCommand only when a
     "file" was given (inlist mode reads+frees per-LC inside RunMatchCommand,
     and leaves m->matchdata/_sortindx unset, so gate strictly on that). */
  if (m->inputfilename != NULL) {
    FreeMatchData(m, m->matchdata);                 /* handles md==NULL */
    free(m->matchdata_sortindx);                    /* NULL when Npoints<=0 */
  }

  free(m);
}

static void free_if(_IfCommand *c)
{
  /* Each -if/-elif/-else command allocates its own exprstring; -fi
     allocates none (ParseIfCommand).  The shared _IfStruct `ifs` is
     allocated once by the -if command and the matching -elif/-else/-fi
     commands merely alias that same pointer, so only the -if owns it.
     ifs->expressions holds machinery-owned _Expression* (free the array
     only); ifs->wasfoundtrue is the InitCommands per-LC flag array. */
  if (c->iftype != VARTOOLS_IFTYPE_FI)
    free(c->exprstring);
  if (c->iftype == VARTOOLS_IFTYPE_IF) {
    free(c->ifs->expressions);
    free(c->ifs->wasfoundtrue);
    free(c->ifs);
  }
  free(c);
}


void FreeCommands(ProgramData *p, Command *c)
{
  int i, slots;

  slots = 1;
  if (p->readallflag && !p->headeronly && !p->inputlistformat &&
      !p->showinputlcformat)
    slots = p->Nlcs;
#ifdef PARALLEL
  else
    slots = p->Nproc_allow;
#endif

  for (i = 0; i < p->Ncommands; i++) {
    free_shared_params(&c[i]);
    switch (c[i].cnum) {
    case CNUM_BLS:
      free_bls(p, c[i].Bls, slots);
      break;
    case CNUM_LS:
      free_ls(c[i].Ls, slots);
      break;
    case CNUM_PHASE:
      free_phase(c[i].Phase, slots);
      break;
    case CNUM_BINLC:
      free_binlc(c[i].Binlc);
      break;
    case CNUM_RESAMPLE:
      free_resample(c[i].Resample);
      break;
    case CNUM_FIXPERBLS:
      free_bls_fix_per(c[i].BlsFixPer, slots);
      break;
    case CNUM_MEDIANFILTER:
      free(c[i].MedianFilter);
      break;
    case CNUM_OUTPUTLCS:
      free_outputlcs(c[i].Outputlcs);
      break;
    case CNUM_PDM:
      free_pdm(c[i].Pdm, slots);
      break;
    case CNUM_FTP:
      free_ftp(c[i].Ftp, slots);
      break;
    case CNUM_MATCHEDFILTER:
      free_matchedfilter(c[i].MatchedFilter, slots);
      break;
    case CNUM_AOV:
      free_aov(c[i].Aov, slots);
      break;
    case CNUM_HARMAOV:
      free_aov_harm(c[i].AovHarm, slots);
      break;
    case CNUM_DFTCLEAN:
      free_dftclean(c[i].Dftclean, slots);
      break;
    case CNUM_AUTOCORR:
      free(c[i].Autocorr);
      break;
    case CNUM_KILLHARM:
      free_killharm(c[i].Killharm, slots);
      break;
    case CNUM_INJECTHARM:
      free_injectharm(c[i].Injectharm, slots);
      break;
    case CNUM_CHI2_NOBIN:
      free_chi2_nobin(c[i].Chi2_NoBin);
      break;
    case CNUM_CHI2_BIN:
      free_chi2_bin(c[i].Chi2_Bin, slots);
      break;
    case CNUM_CHANGEERROR:
      free_changeerror(c[i].Changeerror);
      break;
    case CNUM_RMS_NOBIN:
      free_rms_nobin(c[i].RMS_NoBin);
      break;
    case CNUM_RMS_BIN:
      free_rms_bin(c[i].RMS_Bin, slots);
      break;
    case CNUM_JSTET:
      free_jstet(c[i].Jstet);
      break;
    case CNUM_ALARM:
      free(c[i].Alarm->alarmvals);
      free(c[i].Alarm);
      break;
    case CNUM_VONNEUMANN:
      free(c[i].VonNeumann->etavals);
      free(c[i].VonNeumann);
      break;
    case CNUM_PERCENTILERATIOS:
      free_percentileratios(c[i].Percentileratios, slots);
      break;
    case CNUM_BEYONDNSIGMA:
      free_beyondnsigma(c[i].BeyondNsigma, slots);
      break;
    case CNUM_SLOPESTATS:
      free_slopestats(c[i].Slopestats, slots);
      break;
    case CNUM_CODYM:
      free_codym(c[i].CodyM);
      break;
    case CNUM_CODYQ:
      free_codyq(c[i].CodyQ, slots);
      break;
    case CNUM_RUNLENGTH:
      free_runlength(c[i].Runlength);
      break;
    case CNUM_STRUCTUREFUNCTION:
      free_structurefunction(c[i].StructureFunction, slots);
      break;
    case CNUM_DRWFIT:
      free_drwfit(c[i].DRWFit);
      break;
    case CNUM_FLUXTOMAG:
      free(c[i].Fluxtomag);
      break;
    case CNUM_MAGTOFLUX:
      free(c[i].Magtoflux);
      break;
    case CNUM_CHANGEVARIABLE:
      free(c[i].Changevariable);
      break;
    case CNUM_STATS: {
      _Stats *st = c[i].Stats;
      int k;
      /* varnames[0..Nvar-1] + array: command-owned parse strings.
         vars[]: array command-owned, _Variable* elements machinery-owned.
         statstocalc: parse array. statsout: per-LC 2-D array from
         InitCommands (addcolumn only references its address). pctval:
         NULL-init'd, allocated only for pct/wpct stats. maskvarname:
         NULL-init'd, allocated only with "maskpoints". */
      for (k = 0; k < st->Nvar; k++)
        free(st->varnames[k]);
      free(st->varnames);
      free(st->vars);
      free(st->statstocalc);
      for (k = 0; k < slots; k++)
        free(st->statsout[k]);
      free(st->statsout);
      if (st->pctval) free(st->pctval);
      if (st->maskvarname) free(st->maskvarname);
      free(st);
      break;
    }
    case CNUM_FFT:
      /* All four var-name strings always allocated in ParseFFTCommand
         (a 1-byte "" for the "NULL" sentinel); the _Variable* fields are
         machinery-owned. */
      free(c[i].FFT->inputvarname_real);
      free(c[i].FFT->inputvarname_imag);
      free(c[i].FFT->outputvarname_real);
      free(c[i].FFT->outputvarname_imag);
      free(c[i].FFT);
      break;
    case CNUM_SORTLC:
      /* sortvarname allocated only with a "var" keyword (issortvar);
         not NULL-init'd otherwise, so gate on issortvar. sortvar is a
         machinery-owned _Variable*. */
      if (c[i].SortLC->issortvar) free(c[i].SortLC->sortvarname);
      free(c[i].SortLC);
      break;
    case CNUM_CLIP:
      /* Nclip: per-LC array allocated unconditionally in InitCommands.
         clipvarname: NULL-init'd at parse, strdup'd only with "markclip".
         clipvar is a machinery-owned _Variable*. */
      free(c[i].Clip->Nclip);
      if (c[i].Clip->clipvarname) free(c[i].Clip->clipvarname);
      free(c[i].Clip);
      break;
    case CNUM_EXPRESSION: {
      _ExpressionCommand *e = c[i].ExpressionCommand;
      /* lhsstring/rhsstring always malloc'd in CreateExpressionCommand.
         lhsindexstring1/2 only in the indexed branches (struct is not
         zeroed, so gate on lhs_indx_type). tmpoutvals is registry-owned
         (RegisterDataFromLightCurve); expression/outputvar are
         machinery-owned. outputcolumn_buffer: InitCommands, only if
         outputcolumn. */
      free(e->lhsstring);
      free(e->rhsstring);
      if (e->lhs_indx_type == VARTOOLS_EXPRESSIONCOMMAND_INDEXTYPE_INDEXRANGE) {
        free(e->lhsindexstring1);
        free(e->lhsindexstring2);
      } else if (e->lhs_indx_type ==
                 VARTOOLS_EXPRESSIONCOMMAND_INDEXTYPE_SINGLEINDEX) {
        free(e->lhsindexstring1);
      }
      if (e->outputcolumn) free(e->outputcolumn_buffer);
      free(e);
      break;
    }
    case CNUM_ENSEMBLERESCALESIG:
      /* Three per-LC arrays allocated unconditionally in InitCommands;
         maskvar is a machinery-owned _Variable*. */
      free(c[i].Ensemblerescalesig->rescalefactor);
      free(c[i].Ensemblerescalesig->chi2_old);
      free(c[i].Ensemblerescalesig->chi2_new);
      free(c[i].Ensemblerescalesig);
      break;
    case CNUM_RESCALESIG:
      free(c[i].Rescalesig->rescalefactor);
      free(c[i].Rescalesig->chi2_old);
      free(c[i].Rescalesig->chi2_new);
      free(c[i].Rescalesig);
      break;
    case CNUM_PRINT: {
      _PrintCommand *pr = c[i].PrintCommand;
      int j, k;
      /* dataptr[j] is a per-LC scratch array allocated in InitCommands,
         sized by the variable's datatype; mirror that switch so we free
         only the slots that were allocated (STRING is a nested char*[slots]).
         vars[] elements are machinery-owned _Variable* (free the array only).
         colnames only exists with "columnnames" (not NULL-init'd -> gate on
         iscolname); formatstrings only with "format" (gate on isformat). */
      for (j = 0; j < pr->Nvars; j++) {
        switch (pr->vars[j]->datatype) {
        case VARTOOLS_TYPE_STRING: {
          char **sp = (char **) pr->dataptr[j];
          for (k = 0; k < slots; k++)
            free(sp[k]);
          free(pr->dataptr[j]);
          break;
        }
        case VARTOOLS_TYPE_NUMERIC:
        case VARTOOLS_TYPE_CONVERTJD:
        case VARTOOLS_TYPE_DOUBLE:
        case VARTOOLS_TYPE_FLOAT:
        case VARTOOLS_TYPE_INT:
        case VARTOOLS_TYPE_SHORT:
        case VARTOOLS_TYPE_LONG:
        case VARTOOLS_TYPE_CHAR:
          free(pr->dataptr[j]);
          break;
        }
        free(pr->varnames[j]);
      }
      free(pr->dataptr);
      free(pr->varnames);
      free(pr->vars);
      free(pr->colindx);
      if (pr->iscolname) {
        for (j = 0; j < pr->Nvars; j++)
          free(pr->colnames[j]);
        free(pr->colnames);
      }
      if (pr->isformat) {
        for (j = 0; j < pr->Nvars; j++)
          free(pr->formatstrings[j]);
        free(pr->formatstrings);
      }
      free(pr);
      break;
    }
    case CNUM_DECORR: {
      _Decorr *dc = c[i].Decorr;
      int j, k;
      /* b/b_err: per-LC 2-D from InitCommands (rows only when
         N_decorrterms_total>0). chi2val: per-LC array. */
      for (k = 0; k < slots; k++) {
        if (dc->N_decorrterms_total > 0) {
          free(dc->b[k]);
          free(dc->b_err[k]);
        }
      }
      free(dc->b);
      free(dc->b_err);
      free(dc->chi2val);
      /* parse-time arrays */
      for (j = 0; j < dc->N_globalterms; j++)
        free(dc->global_file_names[j]);
      free(dc->global_file_names);
      free(dc->globalfile_order);
      free(dc->lc_order);
      free(dc->lc_columns);
      /* lcdecorr_terms_in: outer array command-owned; rows are registry-owned
         (RegisterDataFromLightCurve). decorr_terms is wholly registry-owned
         (not freed here). */
      if (dc->N_lcterms > 0) free(dc->lcdecorr_terms_in);
      if (dc->N_decorrterms > 0) free(dc->order);
      /* global decorr data (NULL-init'd at parse, filled by ReadGlobalDecorr);
         either stringid+idx or JD depending on matchstringid. */
      if (dc->globaldecorr_stringid) {
        for (k = 0; k < dc->size_globaldecorrvector; k++)
          free(dc->globaldecorr_stringid[k]);
        free(dc->globaldecorr_stringid);
      }
      if (dc->globaldecorr_stringid_idx) free(dc->globaldecorr_stringid_idx);
      if (dc->globaldecorr_JD) free(dc->globaldecorr_JD);
      if (dc->globaldecorr_terms) {
        for (k = 0; k < dc->size_globaldecorrvector; k++)
          free(dc->globaldecorr_terms[k]);
        free(dc->globaldecorr_terms);
      }
      free(dc);
      break;
    }
    case CNUM_FOURIERFILTER: {
      _FourierFilter *ff = c[i].FourierFilter;
      /* Five per-LC output arrays from InitCommands. */
      free(ff->mean_mag);
      free(ff->rms_in);
      free(ff->rms_out);
      free(ff->nfreqcalc);
      free(ff->nfreqfilt);
      /* Command-owned expr/output strings, all NULL-init'd in the parser.
         The maxfreq/minfreq/resample_delta/gapbreak value arrays are
         registry-owned (RegisterDataFrom*) or NULL; the _Expression and
         _Variable fields and linkedcolumns are machinery-owned. */
      if (ff->filter_exprstring) free(ff->filter_exprstring);
      if (ff->resample_delta_exprstring) free(ff->resample_delta_exprstring);
      if (ff->gapbreak_exprstring) free(ff->gapbreak_exprstring);
      if (ff->maxfreq_exprstring) free(ff->maxfreq_exprstring);
      if (ff->minfreq_exprstring) free(ff->minfreq_exprstring);
      if (ff->ofourier_dir) free(ff->ofourier_dir);
      if (ff->ofourier_format) free(ff->ofourier_format);
      free(ff);
      break;
    }
    case CNUM_INJECTTRANSIT: {
      int j;
      /* paraminject[j] (j<Nparam): per-LC arrays from InitCommands. paramspec[]
         is registry-owned; paramexpr/paramvar are machinery-owned;
         modeloutdir/modelsuffix are fixed char[]. */
      for (j = 0; j < c[i].Injecttransit->Nparam; j++)
        free(c[i].Injecttransit->paraminject[j]);
      free(c[i].Injecttransit);
      break;
    }
    case CNUM_ADDFITSKEYWORD:
      /* keyname/string_fixval/comment_string all NULL-init'd at parse; keyname
         is always set, the others conditionally. keyval_var/lcnumvar are
         machinery-owned _Variable*. */
      if (c[i].AddFitsKeyword->keyname) free(c[i].AddFitsKeyword->keyname);
      if (c[i].AddFitsKeyword->string_fixval)
        free(c[i].AddFitsKeyword->string_fixval);
      if (c[i].AddFitsKeyword->comment_string)
        free(c[i].AddFitsKeyword->comment_string);
      free(c[i].AddFitsKeyword);
      break;
    case CNUM_DIFFFLUXTOMAG:
      /* magstar registered via RegisterDataFromInputList (registry-owned);
         the VT_PARAM companions are machinery-owned. No command heap. */
      free(c[i].DiffFluxtomag);
      break;
    case CNUM_ADDNOISE:
      /* All per-param double** (gammaval/sig_r/sig_w/rho_r/nu_r/bintime) are
         registered via RegisterDataFrom* (registry-owned); the _Variable and
         _Expression companions are machinery-owned. No command heap. */
      free(c[i].AddNoise);
      break;
    case CNUM_CONVERTTIME:
      /* All ra/dec/ppm/obs-coord double** and double* are registered via
         RegisterDataFrom* (registry-owned); ephemfile/leapsecfile/planetdatafile
         are fixed char[MAXLEN]; expr fields are machinery-owned. No command heap. */
      free(c[i].ConvertTime);
      break;
    case CNUM_FINDBLENDS: {
      _FindBlends *fb = c[i].FindBlends;
      int k;
      /* varx/vary/blendamps: per-LC arrays from InitCommands.  varnames and
         varblendnames: char*[slots], each row a MAXLEN buffer.  periods:
         [slots][1] allocated only when pertype != PERTYPE_SPECIFIED (list mode
         registers it via RegisterDataFromInputList).  varxyin is likewise
         registry-owned; linkedcolumn and linkedcolumn_varname are machinery-
         owned; starlistname and outmatchesfilename are fixed char[]. */
      free(fb->varx);
      free(fb->vary);
      free(fb->blendamps);
      for (k = 0; k < slots; k++) {
        free(fb->varnames[k]);
        free(fb->varblendnames[k]);
      }
      free(fb->varnames);
      free(fb->varblendnames);
      if (fb->pertype != PERTYPE_SPECIFIED)
        free_2d(fb->periods, slots);
      free(fb);
      break;
    }
    case CNUM_GETLSAMPTHRESH: {
      _GetLSAmpThresh *g = c[i].GetLSAmpThresh;
      /* period: [slots][1] from InitCommands only when pertype != SPECIFIED
         (list mode registers it via RegisterDataFromInputList => registry-
         owned).  ampthresh_scale/amp: per-LC arrays always allocated.  line:
         getline buffer malloc'd at parse.  listfile: opened once at parse only
         in "file" mode (harm_specsigflag==1) and never closed elsewhere; the
         per-LC infile is opened and fclosed inside getlsampthresh() itself. */
      if (g->pertype != PERTYPE_SPECIFIED)
        free_2d(g->period, slots);
      free(g->ampthresh_scale);
      free(g->amp);
      free(g->line);
      if (g->harm_specsigflag == 1 && g->listfile) fclose(g->listfile);
      free(g);
      break;
    }
    case CNUM_WWZ:
      free_wwz(c[i].WWZ);
      break;
    case CNUM_BLSFIXDURTC:
      free_bls_fix_dur_tc(p, c[i].BlsFixDurTc, slots);
      break;
    case CNUM_BLSFIXPERDURTC:
      free_bls_fix_per_dur_tc(c[i].BlsFixPerDurTc, slots);
      break;
    case CNUM_MANDELAGOLTRANSIT:
      free_mandelagoltransit(c[i].MandelAgolTransit, slots);
      break;
    case CNUM_SOFTENEDTRANSIT:
      free_softenedtransit(c[i].SoftenedTransit, slots);
      break;
    case CNUM_STARSPOT:
      free_starspot(c[i].Starspot, slots);
      break;
    case CNUM_MICROLENS:
      free_microlens(c[i].MicroLens);
      break;
    case CNUM_TFA:
      free_tfa(p, c[i].TFA, slots);
      break;
    case CNUM_SYSREM:
      free_sysrem(p, c[i].Sysrem, slots);
      break;
    case CNUM_TFA_SR:
      free_tfa_sr(p, c[i].TFA_SR, slots);
      break;
    case CNUM_LINFIT:
      free_linfit(c[i].Linfit, slots);
      break;
    case CNUM_NONLINFIT:
      free_nonlinfit(p, c[i].Nonlinfit, slots);
      break;
    case CNUM_IF:
      free_if(c[i].IfCommand);
      break;
    case CNUM_MATCHCOMMAND:
      free_matchcommand(c[i].MatchCommand);
      break;
    case CNUM_SAVELC:
      free_savelc_arrays(c[i].Savelc, slots);
      free(c[i].Savelc);
      break;
    case CNUM_COPYLC: {
      _CopyLC *cp = c[i].CopyLC;
      int j;
      /* cp->s is aliased by c[i].Savelc (set in parsecommandline); free the
         shared _Savelc exactly once, via the CopyLC handle. */
      free_savelc_arrays(cp->s, slots);
      free(cp->s);
      free_savelistdata(cp->SaveListData, slots);
      for (j = 0; j < slots; j++) {
        if (cp->IfStack[j] != NULL) {
          /* IfPtrs elements are _IfStruct owned by the -if commands. */
          free(cp->IfStack[j]->IfPtrs);
          free(cp->IfStack[j]->istrue);
          free(cp->IfStack[j]);
        }
        if (cp->sizearray_IfStruct_wasfoundtrue_copy[j] > 0)
          free(cp->IfStruct_wasfoundtrue_copy[j]);
      }
      free(cp->IfStack);
      free(cp->IfStruct_wasfoundtrue_copy);
      free(cp->sizearray_IfStruct_wasfoundtrue_copy);
      if (cp->lcid_tothreadid) free(cp->lcid_tothreadid);
      free(cp);
      break;
    }
    case CNUM_RESTRICTTIMES:
      free_restricttimes(c[i].RestrictTimes, slots);
      break;
    case CNUM_RESTORETIMES:
      /* ->RestrictTimes aliases an earlier -restricttimes command's struct
         (set in parsecommandline); it is freed by that command's case. */
      free(c[i].RestoreTimes);
      break;
    case CNUM_RESTORELC:
      if (c[i].Restorelc->ispartialrestore) {
        int k;
        for (k = 0; k < c[i].Restorelc->Nrestorevars; k++)
          free(c[i].Restorelc->restorevarnames[k]);
        free(c[i].Restorelc->restorevarnames);
      }
      /* restorevars[] holds machinery-owned _Variable*; free the array only. */
      if (c[i].Restorelc->restorevars) free(c[i].Restorelc->restorevars);
      free(c[i].Restorelc);
      break;
    default:
      /* Command types without a case above are NOT yet freed here, and
         vartools_free_pipeline frees only the p-level globals and the Command
         array itself -- so their sub-struct and InitCommands per-LC arrays
         currently leak at teardown.  Coverage is being extended type by type;
         until then free_shared_params (run for every command above) still
         reclaims their shared setparam/prior_var/outcolumn_suffix fields. */
      break;
    }
  }
}
