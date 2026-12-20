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
/*     This file is part of VARTOOLS version 1.152                      */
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
#include <string.h>

/* Routines for parsing the command line - these are part of the vartools program by J. Hartman */

void increaseNcommands(ProgramData *p, Command **c)
{
  p->Ncommands++;
  int i;
  if(p->Ncommands > p->sizecommandvector)
    {
      p->sizecommandvector += INITCOMMANDSIZE;
      *c = (Command *) realloc(*c,p->sizecommandvector * sizeof(Command));
      /* Start at Ncommands-1 (the just-added command), not Ncommands: realloc
         does not zero, and the first new slot IS this command.  Starting at
         Ncommands left that boundary command's require_sort/require_distinct/
         N_setparam_expr/N_prior_vars/prior_var_* uninitialised on every
         INITCOMMANDSIZE boundary (101st, 201st, ... command), which
         FreeCommands->free_shared_params would then read as garbage. */
      for(i=p->Ncommands-1; i < p->sizecommandvector; i++) {
	(*c)[i].require_sort = 0;
	(*c)[i].require_distinct = 0;
	(*c)[i].N_setparam_expr = 0;
	(*c)[i].N_prior_vars = 0;
	(*c)[i].prior_var_datatypes = NULL;
	(*c)[i].prior_var_vectortypes = NULL;
	(*c)[i].prior_var_names = NULL;
	(*c)[i].prior_vars = NULL;
      }
    }
  (*c)[(p->Ncommands-1)].command_outcolumn_suffix = p->next_command_outcolumn_suffix;
  p->next_command_outcolumn_suffix = NULL;
      
}

void parse_setparam_expr(Command *c, char *exprstr, _Expression **exprptr)
{
  if(!c->N_setparam_expr) {
    if((c->setparam_EvalExprStrings = (char **) malloc(sizeof(char *))) == NULL ||
       (c->setparam_EvalExpressions = (_Expression ***) malloc(sizeof(_Expression **))) == NULL)
      vt_error(ERR_MEMALLOC);
  } else {
    if((c->setparam_EvalExprStrings = (char **) realloc(c->setparam_EvalExprStrings, (c->N_setparam_expr + 1)*sizeof(char *))) == NULL ||
       (c->setparam_EvalExpressions = (_Expression ***) realloc(c->setparam_EvalExpressions, (c->N_setparam_expr + 1)*sizeof(_Expression **))) == NULL)
      vt_error(ERR_MEMALLOC);
  }
  c->setparam_EvalExpressions[c->N_setparam_expr] = exprptr;
  if((c->setparam_EvalExprStrings[c->N_setparam_expr] = malloc(strlen(exprstr)+1)) == NULL)
    vt_error(ERR_MEMALLOC);
  sprintf(c->setparam_EvalExprStrings[c->N_setparam_expr],"%s",exprstr);
  c->N_setparam_expr += 1;
}

void parse_setparam_existingvariable(Command *c, char *varname, _Variable **varptr, char vectortype, char datatype)
{
  if(c->N_prior_vars == 0) {
    if((c->prior_var_datatypes = (char *) malloc(sizeof(char))) == NULL ||
       (c->prior_var_vectortypes = (char *) malloc(sizeof(char))) == NULL ||
       (c->prior_var_names = (char **) malloc(sizeof(char *))) == NULL ||
       (c->prior_vars = (_Variable ***) malloc(sizeof(_Variable **))) == NULL)
      vt_error(ERR_MEMALLOC);
  } else {
    if((c->prior_var_datatypes = (char *) realloc(c->prior_var_datatypes, (c->N_prior_vars + 1)*sizeof(char))) == NULL ||
       (c->prior_var_vectortypes = (char *) realloc(c->prior_var_vectortypes, (c->N_prior_vars + 1)*sizeof(char))) == NULL ||
       (c->prior_var_names = (char **) realloc(c->prior_var_names, (c->N_prior_vars + 1)*sizeof(char *))) == NULL ||
       (c->prior_vars = (_Variable ***) realloc(c->prior_vars, (c->N_prior_vars + 1)*sizeof(_Variable **))) == NULL)
      vt_error(ERR_MEMALLOC);
  }
  if((c->prior_var_names[c->N_prior_vars] = (char *) malloc((strlen(varname)+1)*sizeof(char))) == NULL)
    vt_error(ERR_MEMALLOC);
  sprintf(c->prior_var_names[c->N_prior_vars],"%s",varname);
  c->prior_var_vectortypes[c->N_prior_vars] = vectortype;
  c->prior_var_datatypes[c->N_prior_vars] = datatype;
  c->prior_vars[c->N_prior_vars] = varptr;
  c->N_prior_vars = c->N_prior_vars + 1;
}

#define DEFAULTSIZEKILLHARMTERMS 100

void parsecommandline(int argc, char **argv, ProgramData *p, Command **cptr)
{
  int i, iterm, j, k, cn, l, ll, m, Nlcs, Ncommands;

  FILE *inlist;

  char **inputlistlines, *teststring;
  char *tmpbuf = NULL;
  int buflen = 0;

  int Nkillharmterms;
  int sizeperptrs;
  int *Npers;
  double ***perptrs;
  int sizeinputlistvec = 1000;

  Command *c;

  c = *cptr;

  p->Ncopycommands = 0;
  p->Ncopiestotal = 0;
  p->Ncopies = NULL;
  p->readformatused = 0;
  p->inputlcformatused = 0;
  p->inlistvars = 0;
  p->inlist_lcnames_from_allcolumns = 0;
  p->t = NULL;
  p->mag = NULL;
  p->sig = NULL;
  p->NJD = NULL;
  p->lcnames = NULL;
  p->is_inputlc_fits = NULL;
  p->fits_header_adds = NULL;
  p->stringid = NULL;
  p->stringid_idx = NULL;

  p->Nskipchar = 0;
  p->skipchars = NULL;

  cn = 0;
  for(i=1;i<argc;i++)
    {
      if(strlen(argv[i]) > 1 && (argv[i][0] == '-' && argv[i][1] == '-')) {
	if(buflen < strlen(argv[i])+1) {
	  buflen = strlen(argv[i]) + 1;
	  tmpbuf = realloc(tmpbuf,buflen*sizeof(char));
	}
	sprintf(tmpbuf,"%s",&(argv[i][1]));
	sprintf(argv[i],"%s",tmpbuf);
      }
      /* -i lcname : A single input light curve - allocate memory to store the names and the light curves */
      if(!strncmp(argv[i],"-i",2) && strlen(argv[i]) == 2)
	{
	  iterm = i;
	  if(p->fileflag)
	    help(argv[iterm],p);
	  p->fileflag = 1;
	  if(p->listflag)
	    help(argv[iterm],p);
	  p->Nlcs = 1;
	  if((p->lcnames = (char **) malloc(p->Nlcs * sizeof(char *))) == NULL ||
	     (p->NJD = (int *) malloc(p->Nlcs * sizeof(int))) == NULL ||
	     (p->is_inputlc_fits = (int *) malloc(p->Nlcs * sizeof(int))) == NULL ||
	     (p->fits_header_adds = (_vartools_outlcfits_header_additions *) malloc(p->Nlcs * sizeof(_vartools_outlcfits_header_additions))) == NULL ||
	     (p->skipfaillc = (int *) malloc(p->Nlcs * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<p->Nlcs;j++)
	    {
	      p->is_inputlc_fits[j] = 0;
	      p->fits_header_adds[j].N_added_keywords = 0;
	      p->fits_header_adds[j].size_added_keywords_vec = 0;
	      p->fits_header_adds[j].hdrterms = NULL;
	      p->fits_header_adds[j].N_deleted_keywords = 0;
	      p->fits_header_adds[j].size_deleted_keywords_vec = 0;
	      p->fits_header_adds[j].delterms = NULL;
	      p->fits_header_adds[j].N_header_ops = 0;
	      p->skipfaillc[j] = 0;
	      if((p->lcnames[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	    }
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"-",1) && strlen(argv[i]) == 1)
		{
		  sprintf(p->lcnames[0],"stdin");
		  p->readfromstdinflag = 1;
		}
	      else
		{
		  sprintf(p->lcnames[0],"%s",argv[i]);
		  p->readfromstdinflag = 0;
		}
	    }
	  else
	    help(argv[iterm],p);
#ifdef _USEBINARY_LC
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"binary")) {
	      p->binarylcinput = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
#endif	      
	    
	}

      /* -l lclist : A list of light curves, just store the list-name for now */
      else if(!strncmp(argv[i],"-l",2) && strlen(argv[i]) == 2)
	{
	  iterm = i;
	  p->listflag = 1;
	  if(p->fileflag)
	    help(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"-",1) && strlen(argv[i]) == 1)
		{
		  sprintf(p->lclistname,"stdin");
		  p->readfromstdinflag = 1;
		}
	      else
		{
		  sprintf(p->lclistname,"%s",argv[i]);
		  p->readfromstdinflag = 0;
		}
	    }
	  else
	    help(argv[iterm],p);
	  k = 1;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"column"))
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strcmp(argv[i],"all")) {
			k = 1;
			p->inlist_lcnames_from_allcolumns = 1;
		      } else {
			k = atoi(argv[i]);
		      }
		    }
		  else
		    help(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  p->combinelcs = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"combinelcs"))
		{
		  p->combinelcs = 1;
		  if(p->combinelcinfo == NULL) {
		    p->combinelcinfo = (_CombineLCInfo *) malloc(sizeof(_CombineLCInfo));
		    p->combinelcinfo->combinelcs_delimtype = VARTOOLS_LC_DELIMTYPE_CHAR;
		    p->combinelcinfo->combinelcs_delimchar = ',';
		    p->combinelcinfo->combinelcs_delimstring = NULL;
		    p->combinelcinfo->lcnumvarname = NULL;
		    p->combinelcinfo->lcnumvar = NULL;
		    p->combinelcinfo->Ncombinelcs = NULL;
		    p->combinelcinfo->multilcinputlistvals = NULL;
		    p->combinelcinfo->Nmultilcinputlistvals = 0;
		    p->combinelcinfo->multilcinputlistvals_datatype = NULL;
		    p->combinelcinfo->combinelcnames = NULL;
		  }
		  i++;
		  if(i < argc) {
		    if(!strcmp(argv[i],"delimiter")) {
		      i++;
		      if(i >= argc)
			help(argv[iterm],p);
		      if(strlen(argv[i]) == 1) {
			p->combinelcinfo->combinelcs_delimtype = VARTOOLS_LC_DELIMTYPE_CHAR;
			p->combinelcinfo->combinelcs_delimchar = argv[i][0];
		      } else {
			p->combinelcinfo->combinelcs_delimtype = VARTOOLS_LC_DELIMTYPE_STRING;
			p->combinelcinfo->combinelcs_delimstring = malloc(strlen(argv[i])+1);
			sprintf(p->combinelcinfo->combinelcs_delimstring,"%s",argv[i]);
		      }
		    }
		    else
		      i--;
		  }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      p->combinelcinfo->lcnumvarname = NULL;
		      if(!strcmp(argv[i],"lcnumvar"))
			{
			  i++;
			  if(i >= argc)
			    listcommands(argv[iterm],p);
			  if((p->combinelcinfo->lcnumvarname = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
			    vt_error(ERR_MEMALLOC);
			  sprintf(p->combinelcinfo->lcnumvarname,"%s",argv[i]);
			  p->combinelcinfo->lcnumvar = CreateVariable(p, 
								      p->combinelcinfo->lcnumvarname,
						       VARTOOLS_TYPE_INT,
						       VARTOOLS_VECTORTYPE_LC,
						       NULL);
			  RegisterDataFromLightCurve(p,
						     p->combinelcinfo->lcnumvar->dataptr,
						     VARTOOLS_TYPE_INT,
						     0, 0, -1, 0, 0, NULL, 
						     p->combinelcinfo->lcnumvar, -1,
						     p->combinelcinfo->lcnumvarname);
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;

	  if(!p->combinelcs) {
	    RegisterDataFromInputList(p, 
				      (void *)(&p->lcnames), 
				      VARTOOLS_TYPE_STRING,
				      0, -1, 0, 0, NULL,
				      k, "LC_Name");
	  } else {
	    RegisterDataFromInputList(p, 
				      (void *)(&p->lcnames), 
				      VARTOOLS_TYPE_STRING,
				      0, -1, 0, 0, NULL,
				      -1, "LC_Name");
	    RegisterDataFromInputList(p, 
				      (void *)(&p->combinelcinfo->combinelcnames), 
				      VARTOOLS_TYPE_STRING,
				      -1, -1, 0, 0, NULL,
				      k, "LC_Name");
	    p->combinelcinfo->ncombinelc_coldetindx = k-1;
	  }
	  RegisterDataFromInputList(p, 
				    (void *)(&p->is_inputlc_fits), 
				    VARTOOLS_TYPE_INT,
				    0, -1, 0, 0, "0",
				    -1, "Is_InputLC_FITS");
	  RegisterDataFromInputList(p, 
				    (void *)(&p->skipfaillc), 
				    VARTOOLS_TYPE_INT,
				    0, -1, 0, 0, "0",
				    -1, "SkipFailLC");
				    
#ifdef _USEBINARY_LC
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"binary")) {
	      p->binarylcinput = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
#endif

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"opencommand")) {
	      p->use_lc_open_exec_command = 1;
	      i++;
	      if(i < argc)
		{
		  if((p->lc_open_exec_command_str = (char *) malloc((strlen(argv[i])+1))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  sprintf(p->lc_open_exec_command_str,"%s",argv[i]);
		}
	      else
		help(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;

	}

      /* -copylc Ncopies */
      else if(!strcmp(argv[i],"-copylc"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_COPYLC;
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  c[cn].CopyLC = CreateCopyLCCommand(p,argv[i],cn);
	  c[cn].Savelc = c[cn].CopyLC->s;
	  cn++;
	}

      /* -expr var\"=\"expression */
      else if(!strcmp(argv[i],"-expr"))
	{
	  iterm = i;
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"listvar")) {
	    increaseNcommands(p,&c);
	    c[cn].cnum = CNUM_EXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    c[cn].ExpressionCommand = CreateExpressionCommandWithType(p, argv[i], VARTOOLS_VECTORTYPE_INLIST);
	    cn++;
	  }
	  else if(!strcmp(argv[i],"scalar")) {
	    increaseNcommands(p,&c);
	    c[cn].cnum = CNUM_EXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    c[cn].ExpressionCommand = CreateExpressionCommandWithType(p, argv[i], VARTOOLS_VECTORTYPE_SCALAR);
	    cn++;
	  }
	  else if(!strcmp(argv[i],"const")) {
	    increaseNcommands(p,&c);
	    c[cn].cnum = CNUM_EXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    c[cn].ExpressionCommand = CreateExpressionCommandWithType(p, argv[i], VARTOOLS_VECTORTYPE_CONSTANT);
	    cn++;
	  }
	  else {
	    increaseNcommands(p,&c);
	    c[cn].cnum = CNUM_EXPRESSION;
	    c[cn].ExpressionCommand = CreateExpressionCommand(p, argv[i]);
	    cn++;
	  }
	  /* Optional "outputcolumn" keyword.  Only valid for listvar /
	     scalar / const (where the LHS holds a single value per LC);
	     for the default per-observation LC vectortype an output
	     column would be ill-defined, so we reject it at parse time. */
	  if(i+1 < argc && !strcmp(argv[i+1],"outputcolumn")) {
	    if(c[cn-1].ExpressionCommand->lhs_vectortype_override < 0) {
	      vt_error2(ERR_INVALIDARGUMENTTOEXPR,
			"outputcolumn (only valid when 'listvar', 'scalar', or 'const' is given)");
	    }
	    c[cn-1].ExpressionCommand->outputcolumn = 1;
	    i++;
	  }
	}

      /* -findblends matchrad [\"radec\"] [\"xycol\" colx coly] <\"fix\" period | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum>> [\"starlist\" starlistfile] [\"zeromag\" zeromagval] [\"nofluxconvert\"] [\"Nharm\" Nharm] [\"omatches\" outputmatchfile] */
      else if(!strncmp(argv[i],"-findblends",11) && strlen(argv[i]) == 11)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_FINDBLENDS;
	  if((c[cn].FindBlends = (_FindBlends *) malloc(sizeof(_FindBlends))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  /* Set the default values */
	  increaselinkedcols(p, &(c[cn].FindBlends->linkedcolumn_varname), "1", cn);
	  c[cn].FindBlends->zeromag = 25.0;
	  c[cn].FindBlends->sepstarlist = 0;
	  c[cn].FindBlends->converttoflux = 1;
	  c[cn].FindBlends->radec = 0;
	  c[cn].FindBlends->outputmatches = 0;
	  c[cn].FindBlends->Nharm = 2;
	  i++;
	  if(i < argc)
	    c[cn].FindBlends->matchrad = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"radec",5) && strlen(argv[i]) == 5)
		c[cn].FindBlends->radec = 1;
	      else
		i--;
	    }
	  else
	    i--;
	  k = 0;
	  l = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"xycol",5) && strlen(argv[i]) == 5) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
		i++;
		if(i < argc)
		  l = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].FindBlends->varxyin)),
				    VARTOOLS_TYPE_DOUBLE,
				    2, cn, 1, 1, NULL, k, l,
				    "FINDBLENDS_STAR_XPOS",
				    "FINDBLENDS_STAR_YPOS");
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].FindBlends->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].FindBlends->fixperiod = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
		{
		  c[cn].FindBlends->pertype = PERTYPE_FIXCOLUMN;
		  i++;
		  if(i < argc)
		    increaselinkedcols(p, &(c[cn].FindBlends->linkedcolumn), argv[i], cn);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].FindBlends->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].FindBlends->periods)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "FINDBLENDS_PERIOD");
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"starlist",8) && strlen(argv[i]) == 8)
		{
		  c[cn].FindBlends->sepstarlist = 1;
		  i++;
		  if(i < argc)
		    {
		      strcpy(c[cn].FindBlends->starlistname,argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"zeromag",7) && strlen(argv[i]) == 7)
		{
		  i++;
		  if(i < argc)
		    c[cn].FindBlends->zeromag = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"nofluxconvert",13) && strlen(argv[i]) == 13)
		c[cn].FindBlends->converttoflux = 0;
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Nharm",5) && strlen(argv[i]) == 5)
		{
		  i++;
		  if(i < argc)
		    c[cn].FindBlends->Nharm = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"omatches",8) && strlen(argv[i]) == 8)
		{
		  c[cn].FindBlends->outputmatches = 1;
		  i++;
		  if(i < argc)
		    strcpy(c[cn].FindBlends->outmatchesfilename,argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  if(! c[cn].FindBlends->sepstarlist)
	    p->readallflag = 1;
	  cn++;
	}

      /* -fluxtomag mag_constant offset : converting isis differential flux light curves into magnitudes */
      else if(!strncmp(argv[i],"-difffluxtomag",14) && strlen(argv[i]) == 14)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_DIFFFLUXTOMAG;
	  if((c[cn].DiffFluxtomag = (_DiffFluxtomag *) malloc(sizeof(_DiffFluxtomag))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].DiffFluxtomag, mag_constant1, argv, i);
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].DiffFluxtomag, offset, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  k = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"magcolumn",9) && strlen(argv[i]) == 9) {
	      i++;
	      if(i < argc)
		k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].DiffFluxtomag->magstar)),
				    VARTOOLS_TYPE_DOUBLE,
				    1, cn, 0, 0, NULL, k,
				    "DIFFFLUXTOMAG_MAGSTAR");
	  cn++;
	}

      /* -drwfit
       *   ["mean" <"fit" | "fix" <"var" v | "expr" e | mu> | "subtract">]
       *   ["sigma0" <"var" v | "expr" e | S>]
       *   ["tau0"   <"var" v | "expr" e | T>]
       *   ["mean0"  <"var" v | "expr" e | M>]
       *   ["save" outdir]
       *   ["correctlc" <"smoothed" | "forecast">]
       *   ["modelvar"  <"smoothed" | "forecast"> modelvarname]
       *   ["maskpoints" maskvar]
       *
       * Strict-order trailing keywords per
       * reference_strict_trailing_keyword_parser: each slot uses the
       * positional i++/i-- pattern.  Wrong order or duplicates fall
       * through and are rejected by the main parser as unknown tokens. */
      else if(!strncmp(argv[i],"-drwfit",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_DRWFIT;
	  if((c[cn].DRWFit = (_DRWFit *) malloc(sizeof(_DRWFit))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  c[cn].DRWFit->mean_mode      = DRWFIT_MEAN_FIT;
	  c[cn].DRWFit->have_sigma0    = 0;
	  c[cn].DRWFit->have_tau0      = 0;
	  c[cn].DRWFit->have_mean0     = 0;
	  c[cn].DRWFit->do_save        = 0;
	  c[cn].DRWFit->outdir[0]      = '\0';
	  sprintf(c[cn].DRWFit->suffix, ".drwfit");
	  c[cn].DRWFit->do_correctlc   = 0;
	  c[cn].DRWFit->correctlc_kind = DRWFIT_MODEL_SMOOTHED;
	  c[cn].DRWFit->do_modelvar    = 0;
	  c[cn].DRWFit->modelvar_kind  = DRWFIT_MODEL_SMOOTHED;
	  c[cn].DRWFit->modelvarname   = NULL;
	  c[cn].DRWFit->modelvar       = NULL;
	  c[cn].DRWFit->usemask        = 0;
	  c[cn].DRWFit->maskvar        = NULL;
	  VT_INIT_PARAM(c[cn].DRWFit, mu_fix);
	  VT_INIT_PARAM(c[cn].DRWFit, sigma0);
	  VT_INIT_PARAM(c[cn].DRWFit, tau0);
	  VT_INIT_PARAM(c[cn].DRWFit, mean0);

	  /* "mean" <"fit" | "fix" <var|expr|mu> | "subtract"> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"mean")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"fit")) {
	      c[cn].DRWFit->mean_mode = DRWFIT_MEAN_FIT;
	    } else if(!strcmp(argv[i],"fix")) {
	      c[cn].DRWFit->mean_mode = DRWFIT_MEAN_FIX;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      VT_PARSE_DOUBLE(c[cn].DRWFit, mu_fix, argv, i);
	    } else if(!strcmp(argv[i],"subtract")) {
	      c[cn].DRWFit->mean_mode = DRWFIT_MEAN_SUBTRACT;
	    } else {
	      fprintf(stderr,
		"Error parsing the command-line: -drwfit mean mode must be "
		"'fit', 'fix', or 'subtract' (got '%s')\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "sigma0" <var|expr|S> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"sigma0")) {
	    c[cn].DRWFit->have_sigma0 = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].DRWFit, sigma0, argv, i);
	    if(c[cn].DRWFit->sigma0_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].DRWFit->sigma0 > 0.0)) {
	      fprintf(stderr,
		"Error parsing the command-line: -drwfit sigma0 value "
		"'%s' must be > 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "tau0" <var|expr|T> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"tau0")) {
	    c[cn].DRWFit->have_tau0 = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].DRWFit, tau0, argv, i);
	    if(c[cn].DRWFit->tau0_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].DRWFit->tau0 > 0.0)) {
	      fprintf(stderr,
		"Error parsing the command-line: -drwfit tau0 value '%s' "
		"must be > 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "mean0" <var|expr|M> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"mean0")) {
	    c[cn].DRWFit->have_mean0 = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].DRWFit, mean0, argv, i);
	  } else {
	    i--;
	  }

	  /* "save" outdir -- write a per-LC 8-column aux file
	   * <outdir>/<lcname>.drwfit  with columns
	   *   t  x  sig_meas  x_hat_fwd  Omega_fwd  chi_fwd  x_smoothed  Omega_smoothed
	   * NaN rows preserved for filtered-out points. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"save")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    sprintf(c[cn].DRWFit->outdir, "%s", argv[i]);
	    c[cn].DRWFit->do_save = 1;
	  } else {
	    i--;
	  }

	  /* "correctlc" <"smoothed" | "forecast">
	   * Subtract the chosen model from p->mag[lcnum] in-place so the
	   * next command receives the DRW-detrended LC. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"correctlc")) {
	    c[cn].DRWFit->do_correctlc = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"smoothed")) {
	      c[cn].DRWFit->correctlc_kind = DRWFIT_MODEL_SMOOTHED;
	    } else if(!strcmp(argv[i],"forecast")) {
	      c[cn].DRWFit->correctlc_kind = DRWFIT_MODEL_FORECAST;
	    } else {
	      fprintf(stderr,
		"Error parsing the command-line: -drwfit correctlc kind "
		"must be 'smoothed' or 'forecast' (got '%s')\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "modelvar" <"smoothed" | "forecast"> modelvarname
	   * Store the chosen model in a named per-LC vector variable. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"modelvar")) {
	    c[cn].DRWFit->do_modelvar = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"smoothed")) {
	      c[cn].DRWFit->modelvar_kind = DRWFIT_MODEL_SMOOTHED;
	    } else if(!strcmp(argv[i],"forecast")) {
	      c[cn].DRWFit->modelvar_kind = DRWFIT_MODEL_FORECAST;
	    } else {
	      fprintf(stderr,
		"Error parsing the command-line: -drwfit modelvar kind "
		"must be 'smoothed' or 'forecast' (got '%s')\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if((c[cn].DRWFit->modelvarname =
	        (char *) malloc(strlen(argv[i]) + 1)) == NULL)
	      vt_error(ERR_MEMALLOC);
	    sprintf(c[cn].DRWFit->modelvarname, "%s", argv[i]);
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].DRWFit->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].DRWFit->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      else if(!strncmp(argv[i],"-fluxtomag",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_FLUXTOMAG;
	  if((c[cn].Fluxtomag = (_Fluxtomag *) malloc(sizeof(_Fluxtomag))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Fluxtomag, mag_constant1, argv, i);
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Fluxtomag, offset, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  cn++;
	}

      else if(!strncmp(argv[i],"-magtoflux",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_MAGTOFLUX;
	  if((c[cn].Magtoflux = (_Magtoflux *) malloc(sizeof(_Magtoflux))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  c[cn].Magtoflux->normalize = 0;
	  c[cn].Magtoflux->mag_constant1 = 0.0;
	  VT_INIT_PARAM(c[cn].Magtoflux, mag_constant1);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);

	  if(!strcmp(argv[i], "normalize"))
	    {
	      c[cn].Magtoflux->normalize = 1;
	    }
	  else
	    {
	      VT_PARSE_DOUBLE(c[cn].Magtoflux, mag_constant1, argv, i);
	    }
	  cn++;
	}

      /* -clip clipfactor iter ["niter" num] ["median"] ["markclip" var ["noinitmark"]]: light curve clipping */
      else if(!strncmp(argv[i],"-clip",5) && strlen(argv[i]) == 5)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CLIP;
	  if((c[cn].Clip = (_Clip *) malloc(sizeof(_Clip))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  c[cn].Clip->niter = 0;
	  c[cn].Clip->usemedian = 0;
	  c[cn].Clip->markclip = 0;
	  c[cn].Clip->noinitmark = 0;

	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Clip, sigclip, argv, i);
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i < argc)
	    {
	      VT_PARSE_INT(c[cn].Clip, iter, argv, i);
	      if(c[cn].Clip->iter_source == VARTOOLS_SOURCE_FIXED &&
		 c[cn].Clip->iter != 0 && c[cn].Clip->iter != 1)
		vt_error(ERR_WRONGITER);
	    }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"niter")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      VT_PARSE_INT(c[cn].Clip, niter, argv, i);
	    } else {
	      c[cn].Clip->niter_source = VARTOOLS_SOURCE_FIXED;
	      c[cn].Clip->niter_var = NULL;
	      c[cn].Clip->niter_expr = NULL;
	      i--;
	    }
	  }
	  else {
	    c[cn].Clip->niter_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Clip->niter_var = NULL;
	    c[cn].Clip->niter_expr = NULL;
	    i--;
	  }
	  
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"median")) {
	      c[cn].Clip->usemedian = 1;
	    } else
	      i--;
	  }
	  else
	    i--;

	  c[cn].Clip->clipvarname = NULL;
	  c[cn].Clip->clipvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"markclip")) {
	      c[cn].Clip->markclip = 1;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].Clip->clipvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].Clip->clipvarname,"%s",argv[i]);

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"noinitmark")) {
		  c[cn].Clip->noinitmark = 1;
		} else
		  i--;
	      }
	      else
		i--;

	    } else
	      i--;
	  }
	  else
	    i--;

	  cn++;
	}

      /* -rescalesig ["maskpoints" maskvar]: simple sigma rescaling */
      else if(!strncmp(argv[i],"-rescalesig",11) && strlen(argv[i]) == 11)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_RESCALESIG;
	  if((c[cn].Rescalesig = (_Rescalesig *) malloc(sizeof(_Rescalesig))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Rescalesig->usemask = 0;
	  c[cn].Rescalesig->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Rescalesig->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Rescalesig->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -ensemblerescalesig erssigclip ["maskpoints" maskvar]: ensemble sigma rescaling */
      else if(!strncmp(argv[i],"-ensemblerescalesig",19) && strlen(argv[i]) == 19)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  p->readallflag = 1;
	  c[cn].cnum = CNUM_ENSEMBLERESCALESIG;
	  if((c[cn].Ensemblerescalesig = (_Ensemblerescalesig *) malloc(sizeof(_Ensemblerescalesig))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    c[cn].Ensemblerescalesig->erssigclip = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Ensemblerescalesig->usemask = 0;
	  c[cn].Ensemblerescalesig->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Ensemblerescalesig->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ensemblerescalesig->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -decorr Nglobalterms globalfile1 order1 ... Nlcterms lccolumn1 lcorder1 ... ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-decorr",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_DECORR;
	  p->decorrflag = 1;
	  if((c[cn].Decorr = (_Decorr *) malloc(sizeof(_Decorr))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  /* The globaldecorr_* buffers are allocated later, only when global
	     decorr files are read (ReadGlobalDecorr).  NULL-init them (and the
	     size) so library-mode teardown can free them with a non-NULL guard
	     whether or not that read ever ran. */
	  c[cn].Decorr->size_globaldecorrvector = 0;
	  c[cn].Decorr->globaldecorr_stringid = NULL;
	  c[cn].Decorr->globaldecorr_stringid_idx = NULL;
	  c[cn].Decorr->globaldecorr_JD = NULL;
	  c[cn].Decorr->globaldecorr_terms = NULL;
	  i++;
	  if(i < argc)
	    c[cn].Decorr->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Decorr->zeropointterm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Decorr->subtractfirstterm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Decorr->N_globalterms = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if((c[cn].Decorr->global_file_names = (char **) malloc(c[cn].Decorr->N_globalterms * sizeof(char *))) == NULL ||
	     (c[cn].Decorr->globalfile_order = (int *) malloc(c[cn].Decorr->N_globalterms * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<c[cn].Decorr->N_globalterms;j++)
	    if((c[cn].Decorr->global_file_names[j] = (char *) malloc(MAXLEN * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  for(j=0;j<c[cn].Decorr->N_globalterms;j++)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Decorr->global_file_names[j],"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].Decorr->globalfile_order[j] = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      if(c[cn].Decorr->globalfile_order[j] <= 0)
		vt_error(ERR_WRONGORDER);
	    }
	  i++;
	  if(i < argc)
	    c[cn].Decorr->N_lcterms = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if((c[cn].Decorr->lc_order = (int *) malloc(c[cn].Decorr->N_lcterms * sizeof(int))) == NULL ||
	     (c[cn].Decorr->lc_columns = (int *) malloc(c[cn].Decorr->N_lcterms * sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  
	  if(c[cn].Decorr->N_lcterms > 0) {
	    if((c[cn].Decorr->lcdecorr_terms_in = (double ***) malloc(c[cn].Decorr->N_lcterms * sizeof(double **))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  
	  for(j=0;j<c[cn].Decorr->N_lcterms;j++)
	    {
	      i++;
	      if(i < argc)
		c[cn].Decorr->lc_columns[j] = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].Decorr->lc_order[j] = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      if(c[cn].Decorr->lc_order[j] <= 0)
		vt_error(ERR_WRONGORDER);
	    }
	  c[cn].Decorr->N_decorrterms = c[cn].Decorr->N_globalterms + c[cn].Decorr->N_lcterms;
	  if(c[cn].Decorr->zeropointterm)
	    c[cn].Decorr->N_decorrterms_total = 1;
	  else
	    c[cn].Decorr->N_decorrterms_total = 0;
	  k = 0;
	  if(c[cn].Decorr->N_decorrterms > 0)
	    if((c[cn].Decorr->order = (int *) malloc(c[cn].Decorr->N_decorrterms * sizeof(int))) == NULL)
	      vt_error(ERR_MEMALLOC);
	  for(j=0;j<c[cn].Decorr->N_globalterms;j++)
	    {
	      c[cn].Decorr->order[k] = c[cn].Decorr->globalfile_order[j];
	      c[cn].Decorr->N_decorrterms_total += c[cn].Decorr->order[k];
	      k++;
	    }
	  for(j=0;j<c[cn].Decorr->N_lcterms;j++)
	    {
	      c[cn].Decorr->order[k] = c[cn].Decorr->lc_order[j];
	      c[cn].Decorr->N_decorrterms_total += c[cn].Decorr->order[k];
	      k++;
	    }
	  i++;
	  if(i < argc)
	    c[cn].Decorr->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Decorr->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Decorr->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Decorr->modelsuffix,".decorr.model");
	    }
	  c[cn].Decorr->usemask = 0;
	  c[cn].Decorr->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Decorr->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Decorr->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /*-dftclean nbeam [\"maxfreq\" maxf] [\"outdspec\" dspec_outdir] [\"finddirtypeaks\" Npeaks [\"clip\" clip clipiter]] [\"outwfunc\" wfunc_outdir] [\"clean\" gain SNlimit [\"outcbeam\" cbeam_outdir] [\"outcspec\" cspec_outdir] [\"findcleanpeaks\" Npeaks [\"clip\" clip clipiter]]] [\"useampspec\"] [\"verboseout\"] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-dftclean",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_DFTCLEAN;
	  if((c[cn].Dftclean = (_Dftclean *) malloc(sizeof(_Dftclean))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  i++;
	  if(i < argc)
	    VT_PARSE_INT(c[cn].Dftclean, nbeam, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Dftclean->maxfreq = -1.;
	  VT_INIT_PARAM(c[cn].Dftclean, maxfreq);
	  c[cn].Dftclean->outdspec = 0;
	  c[cn].Dftclean->finddirtypeaks = 0;
	  c[cn].Dftclean->Npeaks_dirty = 0;
	  c[cn].Dftclean->outwspec = 0;
	  c[cn].Dftclean->runclean = 0;
	  c[cn].Dftclean->outcbeam = 0;
	  c[cn].Dftclean->outcspec = 0;
	  c[cn].Dftclean->findcleanpeaks = 0;
	  c[cn].Dftclean->Npeaks_clean = 0;
	  c[cn].Dftclean->useampspec = 0;
	  c[cn].Dftclean->verboseout = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"maxfreq",7) && strlen(argv[i]) == 7)
		{
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Dftclean, maxfreq, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"outdspec",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Dftclean->outdspec = 1;
		  i++;
		  if(i < argc)
		    {
		      sprintf(c[cn].Dftclean->dirtyspec_outdir,"%s",argv[i]);
		      sprintf(c[cn].Dftclean->dirtyspec_suffix,".dftclean.dspec");
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"finddirtypeaks",14) && strlen(argv[i]) == 14)
		{
		  c[cn].Dftclean->finddirtypeaks = 1;
		  i++;
		  if(i < argc)
		    {
		      c[cn].Dftclean->Npeaks_dirty = atoi(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		  c[cn].Dftclean->clip_dirty = 5.0;
		  VT_INIT_PARAM(c[cn].Dftclean, clip_dirty);
		  c[cn].Dftclean->clipiter_dirty = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"clip",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    VT_PARSE_DOUBLE(c[cn].Dftclean, clip_dirty, argv, i);
			  else
			    listcommands(argv[iterm],p);
			  i++;
			  if(i < argc)
			    c[cn].Dftclean->clipiter_dirty = atoi(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else 
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"outwfunc",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Dftclean->outwspec = 1;
		  i++;
		  if(i < argc)
		    {
		      sprintf(c[cn].Dftclean->wspec_outdir,"%s",argv[i]);
		      sprintf(c[cn].Dftclean->wspec_suffix,".dftclean.wfunc");
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"clean",5) && strlen(argv[i]) == 5)
		{
		  c[cn].Dftclean->runclean = 1;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Dftclean, gain, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Dftclean, SNlimit, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"outcbeam",8) && strlen(argv[i]) == 8)
			{
			  c[cn].Dftclean->outcbeam = 1;
			  i++;
			  if(i < argc)
			    {
			      sprintf(c[cn].Dftclean->cbeam_outdir,"%s",argv[i]);
			      sprintf(c[cn].Dftclean->cbeam_suffix,".dftclean.cbeam");
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"outcspec",8) && strlen(argv[i]) == 8)
			{
			  c[cn].Dftclean->outcspec = 1;
			  i++;
			  if(i < argc)
			    {
			      sprintf(c[cn].Dftclean->cspec_outdir,"%s",argv[i]);
			      sprintf(c[cn].Dftclean->cspec_suffix,".dftclean.cspec");
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"findcleanpeaks",14) && strlen(argv[i]) == 14)
			{
			  c[cn].Dftclean->findcleanpeaks = 1;
			  i++;
			  if(i < argc)
			    c[cn].Dftclean->Npeaks_clean = atoi(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			  c[cn].Dftclean->clip_clean = 5.0;
			  VT_INIT_PARAM(c[cn].Dftclean, clip_clean);
			  c[cn].Dftclean->clipiter_clean = 1;
			  i++;
			  if(i < argc)
			    {
			      if(!strncmp(argv[i],"clip",4) && strlen(argv[i]) == 4)
				{
				  i++;
				  if(i < argc)
				    VT_PARSE_DOUBLE(c[cn].Dftclean, clip_clean, argv, i);
				  else
				    listcommands(argv[iterm],p);
				  i++;
				  if(i < argc)
				    c[cn].Dftclean->clipiter_clean = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			  else 
			    i--;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"useampspec",10) && strlen(argv[i]) == 10)
		c[cn].Dftclean->useampspec = 1;
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"verboseout",10) && strlen(argv[i]) == 10)
		c[cn].Dftclean->verboseout = 1;
	      else
		i--;
	    }
	  else
	    i--;
		  
	  c[cn].Dftclean->usemask = 0;
	  c[cn].Dftclean->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Dftclean->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Dftclean->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;

	  cn++;
	}
      
      /* -chi2 ["maskpoints" maskvar]: Calculate un-binned chi2 */
      else if(!strncmp(argv[i],"-chi2",5) && strlen(argv[i]) == 5)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CHI2_NOBIN;
	  if((c[cn].Chi2_NoBin = (_Chi2_NoBin *) malloc(sizeof(_Chi2_NoBin))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Chi2_NoBin->usemask = 0;
	  c[cn].Chi2_NoBin->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Chi2_NoBin->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Chi2_NoBin->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}
      
      /* -chi2bin Nbin bin1 ... binn ["maskpoints" maskvar] : Calculate chi2 in a moving mean filter */
      else if(!strncmp(argv[i],"-chi2bin",8) && strlen(argv[i]) == 8)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CHI2_BIN;
	  if((c[cn].Chi2_Bin = (_Chi2_Bin *) malloc(sizeof(_Chi2_Bin))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    c[cn].Chi2_Bin->Nbin = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);

	  if((c[cn].Chi2_Bin->bintimes = (double *) malloc(c[cn].Chi2_Bin->Nbin * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<c[cn].Chi2_Bin->Nbin;j++)
	    {
	      i++;
	      if(i < argc)
		c[cn].Chi2_Bin->bintimes[j] = atof(argv[i]) / MINUTESPERDAY;
	      else
		listcommands(argv[iterm],p);
	    }
	  c[cn].Chi2_Bin->usemask = 0;
	  c[cn].Chi2_Bin->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Chi2_Bin->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Chi2_Bin->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -changeerror ["maskpoints" maskvar]: Replace the formal errors in a light curve with the light curve RMS */
      else if(!strncmp(argv[i],"-changeerror",12) && strlen(argv[i]) == 12)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CHANGEERROR;
	  if((c[cn].Changeerror = (_Changeerror *) malloc(sizeof(_Changeerror))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Changeerror->usemask = 0;
	  c[cn].Changeerror->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Changeerror->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Changeerror->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -changevariable <\"t\" | \"mag\" | \"err\" | \"id\"> var */
      else if(!strcmp(argv[i],"-changevariable"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CHANGEVARIABLE;
	  if((c[cn].Changevariable = (_Changevariable *) malloc(sizeof(_Changevariable))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"t")) {
	    c[cn].Changevariable->changevar = VARTOOLS_CHANGEVAR_TIME;
	  }
	  else if(!strcmp(argv[i],"mag")) {
	    c[cn].Changevariable->changevar = VARTOOLS_CHANGEVAR_MAG;
	  }
	  else if(!strcmp(argv[i],"err")) {
	    c[cn].Changevariable->changevar = VARTOOLS_CHANGEVAR_ERR;
	  }
	  else if(!strcmp(argv[i],"id")) {
	    c[cn].Changevariable->changevar = VARTOOLS_CHANGEVAR_ID;
	  }
	  else {
	    listcommands(argv[iterm],p);
	  }
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  sprintf(c[cn].Changevariable->newvarname,"%s",argv[i]);
	  cn++;
	}
      /* -restorelc savenumber ["vars" var1,var2,...] */
      else if(!strncmp(argv[i],"-restorelc",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_RESTORELC;
	  if((c[cn].Restorelc = (_Restorelc *) malloc(sizeof(_Restorelc))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      c[cn].Restorelc->savenumber = atoi(argv[i]);
	      /* Get the -savelc command corresponding to this savenumber */
	      m = 0;
	      /* Get the index for the last aov command */
	      for(l = 0; l < cn; l++)
		{
		  if(c[l].cnum == CNUM_SAVELC)
		    m++;
		  if(m == c[cn].Restorelc->savenumber)
		    break;
		}
	      if(m == c[cn].Restorelc->savenumber)
		{
		  c[cn].Restorelc->saveindex = l;
		}
	      else
		vt_error2(ERR_MISSINGSAVELC,argv[i]);
	    }
	  else
	    listcommands(argv[iterm],p);

	  c[cn].Restorelc->ispartialrestore = 0;
	  c[cn].Restorelc->Nrestorevars = 0;
	  c[cn].Restorelc->restorevars = NULL;	  
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"vars")) {
		c[cn].Restorelc->ispartialrestore = 1;
		i++;
		if(i < argc) {
		  c[cn].Restorelc->Nrestorevars = 1;
		  l = 0;
		  while(argv[i][l] != '\0') {
		    if(argv[i][l] == ',')
		      c[cn].Restorelc->Nrestorevars++;
		    l++;
		  }
		  if((c[cn].Restorelc->restorevarnames = (char **) malloc(c[cn].Restorelc->Nrestorevars * sizeof(char *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  l = 0; m = 0;
		  for(k = 0; k < c[cn].Restorelc->Nrestorevars; k++) {
		    while(argv[i][l] != '\0' && argv[i][l] != ',') {
		      l++;
		    }
		    if((c[cn].Restorelc->restorevarnames[k] = (char *) malloc((l - m + 1)*sizeof(char))) == NULL)
		      vt_error(ERR_MEMALLOC);
		    for(ll=m; ll < l; ll++) {
		      c[cn].Restorelc->restorevarnames[k][ll-m] = argv[i][ll];
		    }
		    c[cn].Restorelc->restorevarnames[k][ll-m] = '\0';
		    m = l+1;
		    l = l+1;
		  }
		  if((c[cn].Restorelc->restorevars = (_Variable **) malloc(c[cn].Restorelc->Nrestorevars*sizeof(_Variable *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		} else
		  listcommands(argv[iterm],p);
	      } else {
		i--;
	      }
	    } else {
	    i--;
	  }
	    
	  cn++;
	}

      /* -savelc */
      else if(!strncmp(argv[i],"-savelc",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_SAVELC;
	  if((c[cn].Savelc = (_Savelc *) malloc(sizeof(_Savelc))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  cn++;
	}

      /* -fourierfilter <"full" |
                          "highpass"
                             <"minfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>> |
                          "lowpass"
                             <"maxfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>> |
                          "bandpass"
                             <"minfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>>
                             <"maxfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>> |
                          "bandcut"
                             <"minfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>>
                             <"maxfreq" <"fix" value | 
                                         "list" [\"column\" col] | 
                                         "fixcolumn" <colname | colnum> | 
                                         "expr" expression>> >
                        ["filterexpr" expr] ["fullspec"] ["forcefft"]
                        ["ofourier" outdir ["nameformat" format]] */

      else if(!strcmp(argv[i],"-fourierfilter"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_FOURIERFILTER;
	  if((c[cn].FourierFilter = (_FourierFilter *) malloc(sizeof(_FourierFilter))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(ParseFourierFilterCommand(&i, argc, argv, p, c[cn].FourierFilter, cn))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -print var1[,var2,var3....] ["columnnames" col1[,col2,col3...]] ["format" fmt1[,fmt2,fmt3...]]*/
      else if(!strcmp(argv[i],"-print"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 0;
	  c[cn].require_distinct = 0;
	  c[cn].cnum = CNUM_PRINT;
	  if((c[cn].PrintCommand = (_PrintCommand *) malloc(sizeof(_PrintCommand))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  l = 0;
	  c[cn].PrintCommand->iscolname = 0;
	  c[cn].PrintCommand->isformat = 0;
	  c[cn].PrintCommand->varnames = NULL;
	  c[cn].PrintCommand->formatstrings = NULL;
	  c[cn].PrintCommand->Nvars = 1;
	  while(argv[i][l] != '\0') {
	    if(argv[i][l] == ',')
	      c[cn].PrintCommand->Nvars += 1;
	    l++;
	  }
	  if((c[cn].PrintCommand->varnames = (char **) malloc(c[cn].PrintCommand->Nvars*sizeof(char *))) == NULL ||
	     (c[cn].PrintCommand->vars = (_Variable **) malloc(c[cn].PrintCommand->Nvars*sizeof(_Variable *))) == NULL ||
	     (c[cn].PrintCommand->dataptr = (void **) malloc(c[cn].PrintCommand->Nvars*sizeof(void *))) == NULL ||
	     (c[cn].PrintCommand->colindx = (int *) malloc(c[cn].PrintCommand->Nvars*sizeof(int))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  k = 0;
	  m = 0;
	  for(l = 0; l < c[cn].PrintCommand->Nvars; l++) {
	    c[cn].PrintCommand->colindx[l] = -1;
	    while(argv[i][k] != '\0' && argv[i][k] != ',') {
	      k++;
	    }
	    if((c[cn].PrintCommand->varnames[l] = (char *) malloc((k - m + 1)*sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    for(j=m; j < k; j++) {
	      c[cn].PrintCommand->varnames[l][j-m] = argv[i][j];
	    }
	    c[cn].PrintCommand->varnames[l][j-m] = '\0';
	    parse_setparam_existingvariable(&(c[cn]), c[cn].PrintCommand->varnames[l], &(c[cn].PrintCommand->vars[l]), VARTOOLS_VECTORTYPE_ANY, VARTOOLS_TYPE_ANY);
	    m = k+1;
	    k = k+1;
	  }

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"columnnames")) {
	      c[cn].PrintCommand->iscolname = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      m = 1;
	      l = 0;
	      while(argv[i][l] != '\0') {
		if(argv[i][l] == ',')
		  m += 1;
		l++;
	      }
	      if(m != c[cn].PrintCommand->Nvars)
		vt_error(ERR_PRINTNUMVARSNOTMATCH);
	      if((c[cn].PrintCommand->colnames = (char **) malloc(c[cn].PrintCommand->Nvars*sizeof(char *))) == NULL)
		vt_error(ERR_MEMALLOC);

	      k = 0;
	      m = 0;
	      for(l = 0; l < c[cn].PrintCommand->Nvars; l++) {
		while(argv[i][k] != '\0' && argv[i][k] != ',') {
		  k++;
		}
		if((c[cn].PrintCommand->colnames[l] = (char *) malloc((k - m + 1)*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
		for(j=m; j < k; j++) {
		  c[cn].PrintCommand->colnames[l][j-m] = argv[i][j];
		}
		c[cn].PrintCommand->colnames[l][j-m] = '\0';
		m = k+1;
		k = k+1;
	      }
	    }
	    else
	      i--;
	  }
	  else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"format")) {
	      c[cn].PrintCommand->isformat = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      m = 1;
	      l = 0;
	      while(argv[i][l] != '\0') {
		if(argv[i][l] == ',')
		  m += 1;
		l++;
	      }
	      if(m != c[cn].PrintCommand->Nvars)
		vt_error(ERR_PRINTNUMVARSNOTMATCH);
	      if((c[cn].PrintCommand->formatstrings = (char **) malloc(c[cn].PrintCommand->Nvars*sizeof(char *))) == NULL)
		vt_error(ERR_MEMALLOC);

	      k = 0;
	      m = 0;
	      for(l = 0; l < c[cn].PrintCommand->Nvars; l++) {
		while(argv[i][k] != '\0' && argv[i][k] != ',') {
		  k++;
		}
		if((c[cn].PrintCommand->formatstrings[l] = (char *) malloc((k - m + 1)*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
		for(j=m; j < k; j++) {
		  c[cn].PrintCommand->formatstrings[l][j-m] = argv[i][j];
		}
		c[cn].PrintCommand->formatstrings[l][j-m] = '\0';
		m = k+1;
		k = k+1;
	      }
	    }
	    else
	      i--;
	  }
	  else
	    i--;

	  cn++;
	}

      /* -resample <"nearest" | 
                    "linear"  |
                    "spline"  ["left" yp1] ["right" ypn] |
                    "splinemonotonic" |
                    "bspline" ["nbreaks" nbreaks] ["order" order] >
                   ["file" <"fix" times_file ["column" time_column] |
                            "list" ["listcolumn" col] ["tcolumn" time_column]
                           > |
                    ["tstart" <"fix" tstart | "fixcolumn" <colname | colnum> |
                               "list" ["column" col] | "expr" expression > ]
                    ["tstop" <"fix" tstop | "fixcolumn" <colname | colnum> |
                               "list" ["column" col] | "expr" expression > ]
                    [["delt" <"fix" delt | "fixcolumn" <colname | colnum> |
                               "list" ["column" col] | "expr" expression > ]
                     | ["Npoints" <"fix" Np | "fixcolumn" <colname | colnum> |
                               "list" ["column" col] | "expr" expression > ]]] 
                    ["gaps" <"fix" value | "fixcolumn" <colname | colnum> |
                               "list" ["column" col] | "expr" expression |
                             "frac_min_sep" value | "frac_med_sep" value |
                             "percentile_sep" value >
                     <"nearest" | "linear" | "spline" ["left" yp1] ["right" ypn]
                      | "splinemonotonic" | "bspline" ["nbreaks" nbreaks]
                      ["order" order]>]
                    ["extrap" 
                     <"nearest" | "linear" | "spline" ["left" yp1] ["right" ypn]
                      | "splinemonotonic" | "bspline" ["nbreaks" nbreaks]
                      ["order" order]>]

      */
      else if(!strcmp(argv[i],"-resample"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_RESAMPLE;
	  if((c[cn].Resample = (_Resample *) malloc(sizeof(_Resample))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(ParseResampleCommand(&i, argc, argv, p, c[cn].Resample, cn))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -restricttimes ["exclude"] <"JDrange" minJD maxJD | 
                         "JDrangebylc"
                            <"fix" minJD | "list" ["column" col] | 
                             "fixcolumn" <colname | colnum> |
                             "expr" expression>
                            <"fix" maxJD | "list" ["column" col] | 
                             "fixcolumn" <colname | colnum> |
                             "expr" expression> |
                         "JDlist" JDfilename |
                         "imagelist" imagefilename |
                         "expr" eval_expression>
                         ["markrestrict" markvar]
      */
      else if(!strcmp(argv[i],"-restricttimes"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_RESTRICTTIMES;
	  if((c[cn].RestrictTimes = (_RestrictTimes *) malloc(sizeof(_RestrictTimes))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].RestrictTimes->exclude = 0;
	  c[cn].RestrictTimes->saveexcludedpoints = 0;
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"exclude")) {
	    c[cn].RestrictTimes->exclude = 1;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	  }
	  if(!strcmp(argv[i],"JDrange")) {
	    c[cn].RestrictTimes->restricttype = VARTOOLS_RESTRICTTIMES_JDRANGE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].RestrictTimes->minJDtype = PERTYPE_FIX;
	    c[cn].RestrictTimes->minJDfixval = atof(argv[i]);
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].RestrictTimes->maxJDtype = PERTYPE_FIX;
	    c[cn].RestrictTimes->maxJDfixval = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"JDrangebylc")) {
	    c[cn].RestrictTimes->restricttype = VARTOOLS_RESTRICTTIMES_JDRANGE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"fix"))
	      {
		c[cn].RestrictTimes->minJDtype = PERTYPE_FIX;
		i++;
		if(i < argc)
		  {
		    c[cn].RestrictTimes->minJDfixval = atof(argv[i]);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else if(!strcmp(argv[i],"fixcolumn"))
	      {
		c[cn].RestrictTimes->minJDtype = PERTYPE_FIXCOLUMN;
		i++;
		if(i < argc)
		  increaselinkedcols(p, &(c[cn].RestrictTimes->minJD_linkedcolumn), argv[i], cn);
		else
		  listcommands(argv[iterm],p);
	      }
	    else if(!strcmp(argv[i],"list"))
	      {
		c[cn].RestrictTimes->minJDtype = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strcmp(argv[i],"column")) {
		    i++;
		    if(i < argc)
		      k = atoi(argv[i]);
		    else
		      listcommands(argv[iterm],p);
		  } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].RestrictTimes->minJD)),
					  VARTOOLS_TYPE_DOUBLE,
					  0, cn, 0, 0, NULL, k,
					  "RESTRICTTIMES_MINJD");
	      }
	    else if(!strcmp(argv[i],"expr"))
	      {
		c[cn].RestrictTimes->minJDtype = PERTYPE_EXPR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		RestrictTimes_ParseExpr(&i, argc, argv, p, c[cn].RestrictTimes, 0);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"fix"))
	      {
		c[cn].RestrictTimes->maxJDtype = PERTYPE_FIX;
		i++;
		if(i < argc)
		  {
		    c[cn].RestrictTimes->maxJDfixval = atof(argv[i]);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else if(!strcmp(argv[i],"fixcolumn"))
	      {
		c[cn].RestrictTimes->maxJDtype = PERTYPE_FIXCOLUMN;
		i++;
		if(i < argc)
		  increaselinkedcols(p, &(c[cn].RestrictTimes->maxJD_linkedcolumn), argv[i], cn);
		else
		  listcommands(argv[iterm],p);
	      }
	    else if(!strcmp(argv[i],"list"))
	      {
		c[cn].RestrictTimes->maxJDtype = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strcmp(argv[i],"column")) {
		    i++;
		    if(i < argc)
		      k = atoi(argv[i]);
		    else
		      listcommands(argv[iterm],p);
		  } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].RestrictTimes->maxJD)),
					  VARTOOLS_TYPE_DOUBLE,
					  0, cn, 0, 0, NULL, k,
					  "RESTRICTTIMES_MAXJD");
	      }
	    else if(!strcmp(argv[i],"expr"))
	      {
		c[cn].RestrictTimes->maxJDtype = PERTYPE_EXPR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		RestrictTimes_ParseExpr(&i, argc, argv, p, c[cn].RestrictTimes, 1);
	      }
	    else
	      listcommands(argv[iterm],p);
	  }
	  else if(!strcmp(argv[i],"JDlist")) {
	    c[cn].RestrictTimes->restricttype = VARTOOLS_RESTRICTTIMES_JDLIST;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    RestrictTimes_readJDlist(argv[i],&(c[cn].RestrictTimes->JD_restrictlist),&(c[cn].RestrictTimes->N_restrictlist));
	  }
	  else if(!strcmp(argv[i],"imagelist")) {
	    c[cn].RestrictTimes->restricttype = VARTOOLS_RESTRICTTIMES_IMAGELIST;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    RestrictTimes_readimagelist(argv[i],&(c[cn].RestrictTimes->image_restrictlist),&(c[cn].RestrictTimes->image_restrictlist_indx),&(c[cn].RestrictTimes->N_restrictlist));
	    p->requirestringid = 1;
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].RestrictTimes->restricttype = VARTOOLS_RESTRICTTIMES_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if((c[cn].RestrictTimes->restrictexprstring = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    sprintf(c[cn].RestrictTimes->restrictexprstring,"%s",argv[i]);
	  }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].RestrictTimes->markrestrict = 0;
	  c[cn].RestrictTimes->markvarname = NULL;
	  c[cn].RestrictTimes->markvar = NULL;
	  c[cn].RestrictTimes->noinitmark = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"markrestrict")) {
	      c[cn].RestrictTimes->markrestrict = 1;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].RestrictTimes->markvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].RestrictTimes->markvarname,"%s",argv[i]);

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"noinitmark")) {
		  c[cn].RestrictTimes->noinitmark = 1;
		} else
		  i--;
	      }
	      else
		i--;

	    } else
	      i--;
	  }
	  else
	    i--;
	  cn++;
	}

      /* -restoretimes prior_restricttimes_command */
      else if(!strcmp(argv[i],"-restoretimes")) {
	iterm = i;
	increaseNcommands(p,&c);
	c[cn].cnum = CNUM_RESTORETIMES;
	  if((c[cn].RestoreTimes = (_RestoreTimes *) malloc(sizeof(_RestoreTimes))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      c[cn].RestoreTimes->restrictnum = atoi(argv[i]);
	      /* Get the -savelc command corresponding to this savenumber */
	      m = 0;
	      /* Get the index for the last -restricttimes command */
	      for(l = 0; l < cn; l++)
		{
		  if(c[l].cnum == CNUM_RESTRICTTIMES)
		    m++;
		  if(m == c[cn].RestoreTimes->restrictnum) {
		    if(c[l].RestrictTimes->markrestrict) {
		      vt_error(ERR_RESTORETIMES_MARKRESTRICT);
		    }
		    c[cn].RestoreTimes->RestrictTimes = c[l].RestrictTimes;
		    c[l].RestrictTimes->saveexcludedpoints = 1;
		    break;
		  }
		}
	      if(l >= cn)
		vt_error2(ERR_MISSINGRESTRICTTIMES,argv[i]);
	    }
	  else
	    listcommands(argv[iterm],p);	      
	  cn++;
      }
      
      /* -rms ["maskpoints" maskvar] : Calculate un-binned rms */
      else if(!strncmp(argv[i],"-rms",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_RMS_NOBIN;
	  if((c[cn].RMS_NoBin = (_RMS_NoBin *) malloc(sizeof(_RMS_NoBin))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].RMS_NoBin->usemask = 0;
	  c[cn].RMS_NoBin->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].RMS_NoBin->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].RMS_NoBin->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	      
	  cn++;
	}

      /* -rmsbin Nbin bintime1 ... bintimen [\"maskpoints\" maskvar] : Calculate rms after applying a moving mean filter */
      else if(!strncmp(argv[i],"-rmsbin",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_RMS_BIN;
	  if((c[cn].RMS_Bin = (_RMS_Bin *) malloc(sizeof(_RMS_Bin))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    c[cn].RMS_Bin->Nbin = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if((c[cn].RMS_Bin->bintimes = (double *) malloc(c[cn].RMS_Bin->Nbin * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(j=0;j<c[cn].RMS_Bin->Nbin;j++)
	    {
	      i++;
	      if(i < argc)
		c[cn].RMS_Bin->bintimes[j] = atof(argv[i]) / MINUTESPERDAY;
	      else
		listcommands(argv[iterm],p);
	    }
	  c[cn].RMS_Bin->usemask = 0;
	  c[cn].RMS_Bin->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].RMS_Bin->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].RMS_Bin->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else
	    i--;
	  cn++;
	}

      /* -runlength ["k" <"var" varname | "expr" exprstring | k>]
       *            ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-runlength",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_RUNLENGTH;
	  if((c[cn].Runlength = (_Runlength *) malloc(sizeof(_Runlength))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Defaults: k = 3.0 (fixed source), no maskpoints. */
	  c[cn].Runlength->k = 3.0;
	  c[cn].Runlength->usemask = 0;
	  c[cn].Runlength->maskvar = NULL;
	  VT_INIT_PARAM(c[cn].Runlength, k);

	  /* "k" <"var" v | "expr" e | k> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"k")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].Runlength, k, argv, i);
	    if(c[cn].Runlength->k_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].Runlength->k >= 0.0)) {
	      fprintf(stderr,
	        "Error parsing the command-line: -runlength k value "
	        "'%s' must be >= 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].Runlength->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].Runlength->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -Jstet Jstet_time <"skipnormalize" | dates> [\"maskpoints\" maskvar]*/
      else if(!strncmp(argv[i],"-Jstet",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_JSTET;
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  if((c[cn].Jstet = (_Jstet *) malloc(sizeof(_Jstet))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Jstet->skipnormalize = 0;
	  c[cn].Jstet->datesname[0] = '\0';
	  i++;
	  if(i < argc)
	    c[cn].Jstet->Jstet_time = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc) {
	    /* "skipnormalize" suppresses the vartools (sum_w / wkmax) rescaling
	     * and emits Stetson's original J / L instead.  Backwards compatible:
	     * anything else in this slot is treated as a dates-file path
	     * (vanishingly unlikely that anyone named a dates file
	     * "skipnormalize"). */
	    if(!strcmp(argv[i], "skipnormalize"))
	      c[cn].Jstet->skipnormalize = 1;
	    else
	      sprintf(c[cn].Jstet->datesname,"%s",argv[i]);
	  } else
	    listcommands(argv[iterm],p);
	  c[cn].Jstet->usemask = 0;
	  c[cn].Jstet->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Jstet->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Jstet->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

#ifdef USECFITSIO
      /* -addfitskeyword keyword ["combinelc" lcnumvar] <"TDOUBLE" | "TINT" | "TLONG" | "TSTRING"> <"fix" val | "var" variable> ["comment" commentstring] [\"primary\" | \"extension\"] [\"append\" | \"update\"] */
      else if(!strcmp(argv[i],"-addfitskeyword"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_ADDFITSKEYWORD;
	  if((c[cn].AddFitsKeyword = (_AddFitsKeyword *) malloc(sizeof(_AddFitsKeyword))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  
	  c[cn].AddFitsKeyword->comment_string = NULL;
	  c[cn].AddFitsKeyword->string_fixval = NULL;
	  c[cn].AddFitsKeyword->keyval_var = NULL;
	  c[cn].AddFitsKeyword->keyname = NULL;
	  c[cn].AddFitsKeyword->hdutouse = 0;
	  c[cn].AddFitsKeyword->updateexisting = 1;
	  c[cn].AddFitsKeyword->combinelckeyword = 0;
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if((c[cn].AddFitsKeyword->keyname = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  sprintf(c[cn].AddFitsKeyword->keyname,"%s", argv[i]);
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"combinelc")) {
	      c[cn].AddFitsKeyword->combinelckeyword = 1;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddFitsKeyword->lcnumvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_INT);
	    } else 
	      i--;
	  } else
	    i--;
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"TDOUBLE")) {
	    c[cn].AddFitsKeyword->dtype = VARTOOLS_TYPE_DOUBLE;
	  }
	  else if(!strcmp(argv[i],"TINT")) {
	    c[cn].AddFitsKeyword->dtype = VARTOOLS_TYPE_INT;
	  }
	  else if(!strcmp(argv[i],"TLONG")) {
	    c[cn].AddFitsKeyword->dtype = VARTOOLS_TYPE_LONG;
	  }
	  else if(!strcmp(argv[i],"TSTRING")) {
	    c[cn].AddFitsKeyword->dtype = VARTOOLS_TYPE_STRING;
	  }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].AddFitsKeyword->keyval_source = VARTOOLS_SOURCE_FIXED;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    switch(c[cn].AddFitsKeyword->dtype) {
	    case VARTOOLS_TYPE_DOUBLE:
	      c[cn].AddFitsKeyword->dbl_fixval = atof(argv[i]);
	      break;
	    case VARTOOLS_TYPE_INT:
	      c[cn].AddFitsKeyword->int_fixval = atoi(argv[i]);
	      break;
	    case VARTOOLS_TYPE_LONG:
	      c[cn].AddFitsKeyword->long_fixval = atol(argv[i]);
	      break;
	    case VARTOOLS_TYPE_STRING:
	      if((c[cn].AddFitsKeyword->string_fixval = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].AddFitsKeyword->string_fixval,"%s",argv[i]);
	      break;
	    default:
	      vt_error(ERR_CODEERROR);
	      break;
	    }
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].AddFitsKeyword->keyval_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    switch(c[cn].AddFitsKeyword->dtype) {
	    case VARTOOLS_TYPE_DOUBLE:
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddFitsKeyword->keyval_var), (c[cn].AddFitsKeyword->combinelckeyword ? VARTOOLS_VECTORTYPE_LC : VARTOOLS_VECTORTYPE_INLIST), VARTOOLS_TYPE_DOUBLE);
	      break;
	    case VARTOOLS_TYPE_INT:
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddFitsKeyword->keyval_var), (c[cn].AddFitsKeyword->combinelckeyword ? VARTOOLS_VECTORTYPE_LC : VARTOOLS_VECTORTYPE_INLIST), VARTOOLS_TYPE_INT);
	      break;
	    case VARTOOLS_TYPE_LONG:
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddFitsKeyword->keyval_var), (c[cn].AddFitsKeyword->combinelckeyword ? VARTOOLS_VECTORTYPE_LC : VARTOOLS_VECTORTYPE_INLIST), VARTOOLS_TYPE_LONG);
	      break;
	    case VARTOOLS_TYPE_STRING:
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddFitsKeyword->keyval_var), (c[cn].AddFitsKeyword->combinelckeyword ? VARTOOLS_VECTORTYPE_LC : VARTOOLS_VECTORTYPE_INLIST), VARTOOLS_TYPE_STRING);
	      break;
	    default:
	      vt_error(ERR_CODEERROR);
	      break;
	    }
	  } else {
	    listcommands(argv[iterm],p);
	  }
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"comment")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].AddFitsKeyword->comment_string = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].AddFitsKeyword->comment_string,"%s",argv[i]);
	    }
	    else
	      i--;
	  } else
	    i--;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"primary")) {
	      c[cn].AddFitsKeyword->hdutouse = 0;
	    }
	    else if(!strcmp(argv[i],"extension")) {
	      c[cn].AddFitsKeyword->hdutouse = 1;
	    }
	    else
	      i--;
	  } else
	    i--;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"append")) {
	      c[cn].AddFitsKeyword->updateexisting = 0;
	    }
	    else if(!strcmp(argv[i],"update")) {
	      c[cn].AddFitsKeyword->updateexisting = 1;
	    }
	    else
	      i--;
	  } else
	    i--;
	  cn++;
	}
#endif

      /* -addnoise <"gamma" <"fix" val | "list">> <"sig_red" <"fix" val | "list">> <"sig_white <"fix" val | "list">> */
      else if(!strncmp(argv[i],"-addnoise",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_ADDNOISE;
	  if((c[cn].AddNoise = (_AddNoise *) malloc(sizeof(_AddNoise))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"white")) {
	    c[cn].AddNoise->noise_type = VARTOOLS_ADDNOISE_WHITE;
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_white",9) && strlen(argv[i]) == 9)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_w_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_w)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_WHITE");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	  }
	  else if(!strcmp(argv[i],"squareexp") ||
		  !strcmp(argv[i],"exp")) {
	    c[cn].require_distinct = 1;
	    c[cn].require_sort = 1;
	    if(!strcmp(argv[i],"squareexp")) {
	      c[cn].AddNoise->noise_type = VARTOOLS_ADDNOISE_COVAR_SQUAREDEXPONENTIAL;
	    }
	    else if(!strcmp(argv[i],"exp")) {
	      c[cn].AddNoise->noise_type = VARTOOLS_ADDNOISE_COVAR_EXPONENTIAL;
	    }
	    i++;
	    if(i < argc)
	      {
		if(!strcmp(argv[i],"rho"))
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->rho_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->rho_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->rho_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc)
			      {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				  {
				    i++;
				    if(i < argc)
				      k = atoi(argv[i]);
				    else
				      listcommands(argv[iterm],p);
				  }
				else
				  i--;
			      }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->rho_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_RHO");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_red",7) && strlen(argv[i]) == 7)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_RED");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_white",9) && strlen(argv[i]) == 9)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_w_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_w)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_WHITE");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);

	    i++;
	    if(i < argc)
	      {
		if(!strcmp(argv[i],"bintime"))
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->bintime_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->bintime_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->bintime_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->bintime)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_BINTIME");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else {
		  i--;
		  c[cn].AddNoise->bintime_type = PERTYPE_FIX;
		  c[cn].AddNoise->bintime_fix = -1.0;
		}
	      }
	    else {
	      i--;
	      c[cn].AddNoise->bintime_type = PERTYPE_FIX;
	      c[cn].AddNoise->bintime_fix = -1.0;
	    }
	  }
	  else if(!strcmp(argv[i],"matern")) {
	    c[cn].require_distinct = 1;
	    c[cn].require_sort = 1;
	    c[cn].AddNoise->noise_type = VARTOOLS_ADDNOISE_COVAR_MATERN;
	    i++;
	    if(i < argc)
	      {
		if(!strcmp(argv[i],"nu"))
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->nu_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->nu_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->nu_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->nu_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->nu_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->nu_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->nu_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc)
			      {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				  {
				    i++;
				    if(i < argc)
				      k = atoi(argv[i]);
				    else
				      listcommands(argv[iterm],p);
				  }
				else
				  i--;
			      }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->nu_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_NU");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strcmp(argv[i],"rho"))
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->rho_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->rho_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->rho_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->rho_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc)
			      {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				  {
				    i++;
				    if(i < argc)
				      k = atoi(argv[i]);
				    else
				      listcommands(argv[iterm],p);
				  }
				else
				  i--;
			      }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->rho_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_RHO");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_red",7) && strlen(argv[i]) == 7)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_RED");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_white",9) && strlen(argv[i]) == 9)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_w_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_w)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_WHITE");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);

	    i++;
	    if(i < argc)
	      {
		if(!strcmp(argv[i],"bintime"))
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->bintime_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->bintime_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->bintime_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->bintime_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->bintime)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_BINTIME");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else {
		  i--;
		  c[cn].AddNoise->bintime_type = PERTYPE_FIX;
		  c[cn].AddNoise->bintime_fix = -1.0;
		}
	      }
	    else {
	      i--;
	      c[cn].AddNoise->bintime_type = PERTYPE_FIX;
	      c[cn].AddNoise->bintime_fix = -1.0;
	    }
	  }
#ifdef _HAVE_GSL
	  else if(!strcmp(argv[i],"wavelet")) {
	    c[cn].require_distinct = 1;
	    c[cn].require_sort = 1;
	    c[cn].AddNoise->noise_type = VARTOOLS_ADDNOISE_WAVELET;
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"gamma",5) && strlen(argv[i]) == 5)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->gammaval_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->gammaval_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->gammaval_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->gammaval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->gammaval_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->gammaval_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->gammaval_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc)
			      {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				  {
				    i++;
				    if(i < argc)
				      k = atoi(argv[i]);
				    else
				      listcommands(argv[iterm],p);
				  }
				else
				  i--;
			      }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->gammaval)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_GAMMA");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_red",7) && strlen(argv[i]) == 7)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_r_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_r_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_r_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_r)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_RED");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	    i++;
	    if(i < argc)
	      {
		if(!strncmp(argv[i],"sig_white",9) && strlen(argv[i]) == 9)
		  {
		    i++;
		    if(i < argc)
		      {
			if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_FIX;
			    i++;
			    if(i < argc)
			      c[cn].AddNoise->sig_w_fix = atof(argv[i]);
			    else
			      listcommands(argv[iterm],p);
			  }
			else if(!strcmp(argv[i],"var"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_VAR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  }
			else if(!strcmp(argv[i],"expr"))
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_EXPR;
			    i++;
			    if(i >= argc) listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AddNoise->sig_w_expr));
			  }
			else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			  {
			    c[cn].AddNoise->sig_w_type = PERTYPE_SPECIFIED;
			    k = 0;
			    i++;
			    if(i < argc) {
			      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
				{
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				}
			      else
				i--;
			    }
			    else
			      i--;
			    RegisterDataFromInputList(p, 
						      (void *)(&(c[cn].AddNoise->sig_w)),
						      VARTOOLS_TYPE_DOUBLE,
						      1, cn, 0, 0, NULL, k,
						      "ADDNOISE_SIGMA_WHITE");
			  }
			else
			  listcommands(argv[iterm],p);
		      }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else
	      listcommands(argv[iterm],p);
	  }
#endif
	  else
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -alarm [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-alarm",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_ALARM;
	  if((c[cn].Alarm = (_Alarm *) malloc(sizeof(_Alarm))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Alarm->usemask = 0;
	  c[cn].Alarm->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Alarm->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Alarm->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else
	    i--;
	  cn++;
	}

      /* -vonNeumann [\"weighted\"] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-vonNeumann",11) && strlen(argv[i]) == 11)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_VONNEUMANN;
	  if((c[cn].VonNeumann = (_VonNeumann *) malloc(sizeof(_VonNeumann))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].VonNeumann->weighted = 0;
	  c[cn].VonNeumann->usemask = 0;
	  c[cn].VonNeumann->maskvar = NULL;
	  /* Trailing strict-order keywords: weighted, maskpoints. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"weighted")) {
	    c[cn].VonNeumann->weighted = 1;
	  } else {
	    i--;
	  }
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].VonNeumann->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].VonNeumann->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}
      
      /* -percentileratios [\"percentilepairs\" p1:q1,p2:q2,...,pN:qN] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-percentileratios",17) && strlen(argv[i]) == 17)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_PERCENTILERATIOS;
	  if((c[cn].Percentileratios = (_Percentileratios *) malloc(sizeof(_Percentileratios))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Default pairs: (5:95, 1:99).  Replaced wholesale if the
	   * "percentilepairs" keyword is given. */
	  c[cn].Percentileratios->Npairs = 2;
	  if((c[cn].Percentileratios->plow = (double *) malloc(2 * sizeof(double))) == NULL ||
	     (c[cn].Percentileratios->phigh = (double *) malloc(2 * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Percentileratios->plow[0] = 5.0;
	  c[cn].Percentileratios->phigh[0] = 95.0;
	  c[cn].Percentileratios->plow[1] = 1.0;
	  c[cn].Percentileratios->phigh[1] = 99.0;
	  c[cn].Percentileratios->usemask = 0;
	  c[cn].Percentileratios->maskvar = NULL;

	  i++;
	  if(i < argc && !strcmp(argv[i],"percentilepairs")) {
	    int kk, i1, i2, j, lentmp, Npairs;
	    char *tmpstring;
	    double pval, qval, tmp;
	    int pp, dup;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);

	    /* Count commas to get Npairs. */
	    Npairs = 1;
	    j = 0;
	    while(argv[i][j] != '\0') {
	      if(argv[i][j] == ',') Npairs++;
	      j++;
	    }

	    free(c[cn].Percentileratios->plow);
	    free(c[cn].Percentileratios->phigh);
	    if((c[cn].Percentileratios->plow = (double *) malloc(Npairs * sizeof(double))) == NULL ||
	       (c[cn].Percentileratios->phigh = (double *) malloc(Npairs * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    lentmp = 256;
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    i1 = 0;
	    i2 = 0;
	    for(kk = 0; kk < Npairs; kk++) {
	      while(argv[i][i2] != '\0' && argv[i][i2] != ',')
		i2++;
	      if((i2 - i1 + 1) > lentmp) {
		lentmp = 2*(i2 - i1 + 1);
		if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	      for(j = i1; j < i2; j++) tmpstring[j - i1] = argv[i][j];
	      tmpstring[i2 - i1] = '\0';

	      if(sscanf(tmpstring, "%lf:%lf", &pval, &qval) != 2) {
		fprintf(stderr,
		  "Error parsing the command-line: invalid percentile pair '%s' "
		  "for -percentileratios; expected p:q\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(pval <= 0.0 || pval >= 100.0 ||
		 qval <= 0.0 || qval >= 100.0) {
		fprintf(stderr,
		  "Error parsing the command-line: percentile pair '%s' "
		  "for -percentileratios has values outside (0, 100)\n",
		  tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(pval == qval) {
		fprintf(stderr,
		  "Error parsing the command-line: percentile pair '%s' "
		  "for -percentileratios has p == q\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(pval > qval) {
		tmp = pval; pval = qval; qval = tmp;
	      }
	      for(pp = 0; pp < kk; pp++) {
		dup = (c[cn].Percentileratios->plow[pp] == pval) &&
		      (c[cn].Percentileratios->phigh[pp] == qval);
		if(dup) {
		  fprintf(stderr,
		    "Error parsing the command-line: duplicate percentile pair "
		    "%g:%g for -percentileratios\n", pval, qval);
		  listcommands(argv[iterm], p);
		}
	      }
	      c[cn].Percentileratios->plow[kk] = pval;
	      c[cn].Percentileratios->phigh[kk] = qval;

	      i1 = i2 + 1;
	      i2 = i2 + 1;
	    }
	    free(tmpstring);
	    c[cn].Percentileratios->Npairs = Npairs;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].Percentileratios->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].Percentileratios->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -beyondNsigma ["Nvalues" N1,N2,...,Nk] ["useMAD"] ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-beyondNsigma",13) && strlen(argv[i]) == 13)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_BEYONDNSIGMA;
	  if((c[cn].BeyondNsigma = (_BeyondNsigma *) malloc(sizeof(_BeyondNsigma))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Defaults: N = [1, 3, 5], sigma = stddev. */
	  c[cn].BeyondNsigma->NN = 3;
	  if((c[cn].BeyondNsigma->Nvalues = (double *) malloc(3 * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].BeyondNsigma->Nvalues[0] = 1.0;
	  c[cn].BeyondNsigma->Nvalues[1] = 3.0;
	  c[cn].BeyondNsigma->Nvalues[2] = 5.0;
	  c[cn].BeyondNsigma->useMAD = 0;
	  c[cn].BeyondNsigma->usemask = 0;
	  c[cn].BeyondNsigma->maskvar = NULL;

	  /* "Nvalues" N1,N2,...,Nk */
	  i++;
	  if(i < argc && !strcmp(argv[i],"Nvalues")) {
	    int kk, i1, i2, j, lentmp, NN;
	    char *tmpstring;
	    double nval;
	    int pp, dup;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);

	    /* Count commas to get NN. */
	    NN = 1;
	    j = 0;
	    while(argv[i][j] != '\0') {
	      if(argv[i][j] == ',') NN++;
	      j++;
	    }

	    free(c[cn].BeyondNsigma->Nvalues);
	    if((c[cn].BeyondNsigma->Nvalues = (double *) malloc(NN * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    lentmp = 256;
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    i1 = 0;
	    i2 = 0;
	    for(kk = 0; kk < NN; kk++) {
	      while(argv[i][i2] != '\0' && argv[i][i2] != ',')
		i2++;
	      if((i2 - i1 + 1) > lentmp) {
		lentmp = 2*(i2 - i1 + 1);
		if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	      for(j = i1; j < i2; j++) tmpstring[j - i1] = argv[i][j];
	      tmpstring[i2 - i1] = '\0';

	      if(sscanf(tmpstring, "%lf", &nval) != 1) {
		fprintf(stderr,
		  "Error parsing the command-line: invalid N value '%s' "
		  "for -beyondNsigma; expected a positive number\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(nval <= 0.0) {
		fprintf(stderr,
		  "Error parsing the command-line: N value '%s' "
		  "for -beyondNsigma must be > 0\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      for(pp = 0; pp < kk; pp++) {
		dup = (c[cn].BeyondNsigma->Nvalues[pp] == nval);
		if(dup) {
		  fprintf(stderr,
		    "Error parsing the command-line: duplicate N value "
		    "%g for -beyondNsigma\n", nval);
		  listcommands(argv[iterm], p);
		}
	      }
	      c[cn].BeyondNsigma->Nvalues[kk] = nval;

	      i1 = i2 + 1;
	      i2 = i2 + 1;
	    }
	    free(tmpstring);
	    c[cn].BeyondNsigma->NN = NN;
	  } else {
	    i--;
	  }

	  /* "useMAD" */
	  i++;
	  if(i < argc && !strcmp(argv[i],"useMAD")) {
	    c[cn].BeyondNsigma->useMAD = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].BeyondNsigma->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].BeyondNsigma->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -slopestats ["bintime" B1,B2,...,Bk] ["binshift" S]
       *             ["threshold" T1,T2,...,Tj] ["maxgap" maxgap]
       *             ["useMAD"] ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-slopestats",11) && strlen(argv[i]) == 11)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_SLOPESTATS;
	  if((c[cn].Slopestats = (_Slopestats *) malloc(sizeof(_Slopestats))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Defaults: no binning, no binshift, threshold = [3.0], no
	     maxgap, sigma = stddev, no maskpoints. */
	  c[cn].Slopestats->has_binning = 0;
	  c[cn].Slopestats->N_bin = 1;
	  c[cn].Slopestats->bintimes = NULL;
	  c[cn].Slopestats->has_binshift = 0;
	  c[cn].Slopestats->binshift = 0.0;
	  c[cn].Slopestats->N_thresh = 1;
	  if((c[cn].Slopestats->thresholds = (double *) malloc(1 * sizeof(double))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Slopestats->thresholds[0] = 3.0;
	  c[cn].Slopestats->has_maxgap = 0;
	  c[cn].Slopestats->maxgap = 0.0;
	  c[cn].Slopestats->useMAD = 0;
	  c[cn].Slopestats->usemask = 0;
	  c[cn].Slopestats->maskvar = NULL;

	  /* "bintime" B1,B2,...,Bk */
	  i++;
	  if(i < argc && !strcmp(argv[i],"bintime")) {
	    int kk, i1, i2, j, lentmp, NB;
	    char *tmpstring;
	    double bval;
	    int pp, dup;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);

	    NB = 1;
	    j = 0;
	    while(argv[i][j] != '\0') {
	      if(argv[i][j] == ',') NB++;
	      j++;
	    }

	    if((c[cn].Slopestats->bintimes = (double *) malloc(NB * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    lentmp = 256;
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    i1 = 0;
	    i2 = 0;
	    for(kk = 0; kk < NB; kk++) {
	      while(argv[i][i2] != '\0' && argv[i][i2] != ',')
		i2++;
	      if((i2 - i1 + 1) > lentmp) {
		lentmp = 2*(i2 - i1 + 1);
		if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	      for(j = i1; j < i2; j++) tmpstring[j - i1] = argv[i][j];
	      tmpstring[i2 - i1] = '\0';

	      if(sscanf(tmpstring, "%lf", &bval) != 1) {
		fprintf(stderr,
		  "Error parsing the command-line: invalid bintime value '%s' "
		  "for -slopestats; expected a positive number\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(bval <= 0.0) {
		fprintf(stderr,
		  "Error parsing the command-line: bintime value '%s' "
		  "for -slopestats must be > 0\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      for(pp = 0; pp < kk; pp++) {
		dup = (c[cn].Slopestats->bintimes[pp] == bval);
		if(dup) {
		  fprintf(stderr,
		    "Error parsing the command-line: duplicate bintime value "
		    "%g for -slopestats\n", bval);
		  listcommands(argv[iterm], p);
		}
	      }
	      c[cn].Slopestats->bintimes[kk] = bval;

	      i1 = i2 + 1;
	      i2 = i2 + 1;
	    }
	    free(tmpstring);
	    c[cn].Slopestats->has_binning = 1;
	    c[cn].Slopestats->N_bin = NB;
	  } else {
	    i--;
	  }

	  /* "binshift" S */
	  i++;
	  if(i < argc && !strcmp(argv[i],"binshift")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(sscanf(argv[i], "%lf", &(c[cn].Slopestats->binshift)) != 1) {
	      fprintf(stderr,
		"Error parsing the command-line: invalid binshift value "
		"'%s' for -slopestats; expected a number\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	    c[cn].Slopestats->has_binshift = 1;
	  } else {
	    i--;
	  }

	  /* "threshold" T1,T2,...,Tj */
	  i++;
	  if(i < argc && !strcmp(argv[i],"threshold")) {
	    int kk, i1, i2, j, lentmp, NT;
	    char *tmpstring;
	    double tval;
	    int pp, dup;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);

	    NT = 1;
	    j = 0;
	    while(argv[i][j] != '\0') {
	      if(argv[i][j] == ',') NT++;
	      j++;
	    }

	    free(c[cn].Slopestats->thresholds);
	    if((c[cn].Slopestats->thresholds = (double *) malloc(NT * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    lentmp = 256;
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);

	    i1 = 0;
	    i2 = 0;
	    for(kk = 0; kk < NT; kk++) {
	      while(argv[i][i2] != '\0' && argv[i][i2] != ',')
		i2++;
	      if((i2 - i1 + 1) > lentmp) {
		lentmp = 2*(i2 - i1 + 1);
		if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		  vt_error(ERR_MEMALLOC);
	      }
	      for(j = i1; j < i2; j++) tmpstring[j - i1] = argv[i][j];
	      tmpstring[i2 - i1] = '\0';

	      if(sscanf(tmpstring, "%lf", &tval) != 1) {
		fprintf(stderr,
		  "Error parsing the command-line: invalid threshold value '%s' "
		  "for -slopestats; expected a positive number\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      if(tval <= 0.0) {
		fprintf(stderr,
		  "Error parsing the command-line: threshold value '%s' "
		  "for -slopestats must be > 0\n", tmpstring);
		listcommands(argv[iterm], p);
	      }
	      for(pp = 0; pp < kk; pp++) {
		dup = (c[cn].Slopestats->thresholds[pp] == tval);
		if(dup) {
		  fprintf(stderr,
		    "Error parsing the command-line: duplicate threshold value "
		    "%g for -slopestats\n", tval);
		  listcommands(argv[iterm], p);
		}
	      }
	      c[cn].Slopestats->thresholds[kk] = tval;

	      i1 = i2 + 1;
	      i2 = i2 + 1;
	    }
	    free(tmpstring);
	    c[cn].Slopestats->N_thresh = NT;
	  } else {
	    i--;
	  }

	  /* "maxgap" maxgap */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maxgap")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(sscanf(argv[i], "%lf", &(c[cn].Slopestats->maxgap)) != 1) {
	      fprintf(stderr,
		"Error parsing the command-line: invalid maxgap value '%s' "
		"for -slopestats; expected a positive number\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	    if(c[cn].Slopestats->maxgap <= 0.0) {
	      fprintf(stderr,
		"Error parsing the command-line: maxgap value '%s' "
		"for -slopestats must be > 0\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	    c[cn].Slopestats->has_maxgap = 1;
	  } else {
	    i--;
	  }

	  /* "useMAD" */
	  i++;
	  if(i < argc && !strcmp(argv[i],"useMAD")) {
	    c[cn].Slopestats->useMAD = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].Slopestats->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].Slopestats->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }

	  /* Validation: binshift requires bintime. */
	  if(c[cn].Slopestats->has_binshift && !c[cn].Slopestats->has_binning) {
	    fprintf(stderr,
	      "Error parsing the command-line: -slopestats binshift "
	      "requires bintime to be specified\n");
	    listcommands(argv[iterm], p);
	  }
	  cn++;
	}

      /* -CodyM "trendwindow" <"var" v | "expr" e | Wt>
       *        ["outlierwindow" <"var" v | "expr" e | Wo>]
       *        ["sigclip" <"var" v | "expr" e | S>]
       *        ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-CodyM",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_CODYM;
	  if((c[cn].CodyM = (_CodyM *) malloc(sizeof(_CodyM))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Defaults: no outlier window (single-stage), sigclip = 5.0,
	     no maskpoints; all numeric params start fixed-source. */
	  c[cn].CodyM->has_outlierwindow = 0;
	  c[cn].CodyM->sigclip = 5.0;
	  c[cn].CodyM->usemask = 0;
	  c[cn].CodyM->maskvar = NULL;
	  VT_INIT_PARAM(c[cn].CodyM, trendwindow);
	  VT_INIT_PARAM(c[cn].CodyM, outlierwindow);
	  VT_INIT_PARAM(c[cn].CodyM, sigclip);

	  /* Required "trendwindow" <"var" v | "expr" e | Wt>. */
	  i++;
	  if(i >= argc || strcmp(argv[i],"trendwindow"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  VT_PARSE_DOUBLE(c[cn].CodyM, trendwindow, argv, i);
	  if(c[cn].CodyM->trendwindow_source == VARTOOLS_SOURCE_FIXED &&
	     !(c[cn].CodyM->trendwindow > 0.0)) {
	    fprintf(stderr,
	      "Error parsing the command-line: -CodyM trendwindow value "
	      "'%s' must be > 0\n", argv[i]);
	    listcommands(argv[iterm],p);
	  }

	  /* "outlierwindow" <"var" v | "expr" e | Wo> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"outlierwindow")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].CodyM, outlierwindow, argv, i);
	    if(c[cn].CodyM->outlierwindow_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].CodyM->outlierwindow > 0.0)) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyM outlierwindow value "
	        "'%s' must be > 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	    c[cn].CodyM->has_outlierwindow = 1;
	  } else {
	    i--;
	  }

	  /* "sigclip" <"var" v | "expr" e | S> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"sigclip")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].CodyM, sigclip, argv, i);
	    if(c[cn].CodyM->sigclip_source == VARTOOLS_SOURCE_FIXED &&
	       c[cn].CodyM->sigclip < 0.0) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyM sigclip value "
	        "'%s' must be >= 0 (0 disables outlier rejection)\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].CodyM->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].CodyM->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -CodyQ <"aov" | "ls" | "bls" | "pdm" | "ftp" | "injectharm" |
       *        "fix" period | "fixcolumn" <colname|colnum> |
       *        "list" ["column" col] | "var" varname | "expr" exprstring>
       *        "trendwindow" <"var" v | "expr" e | Wt>
       *        ["phasesmooth" <"var" v | "expr" e | f>]
       *        ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-CodyQ",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_CODYQ;
	  if((c[cn].CodyQ = (_CodyQ *) malloc(sizeof(_CodyQ))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  /* Defaults: phasesmooth = 0.25 (Cody), no maskpoints; numeric
	     params start fixed-source; period storage is allocated later
	     by initcommands or by RegisterDataFromInputList. */
	  c[cn].CodyQ->phasesmooth = 0.25;
	  c[cn].CodyQ->usemask = 0;
	  c[cn].CodyQ->maskvar = NULL;
	  c[cn].CodyQ->linkedcolumn = NULL;
	  c[cn].CodyQ->fixedperiod = 0.0;
	  c[cn].CodyQ->fixedperiod_var = NULL;
	  c[cn].CodyQ->fixedperiod_expr = NULL;
	  c[cn].CodyQ->period = NULL;
	  c[cn].CodyQ->lastaovindex = -1;
	  c[cn].CodyQ->lastlsindex = -1;
	  c[cn].CodyQ->lastblsindex = -1;
	  c[cn].CodyQ->lastpdmindex = -1;
	  c[cn].CodyQ->lastftpindex = -1;
	  c[cn].CodyQ->lastinjectharmindex = -1;
	  VT_INIT_PARAM(c[cn].CodyQ, trendwindow);
	  VT_INIT_PARAM(c[cn].CodyQ, phasesmooth);

	  /* Required period source. */
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"aov")) {
	    c[cn].CodyQ->pertype = PERTYPE_AOV;
	    m = -1;
	    for(l = 0; l < cn; l++)
	      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV) m = l;
	    if(m < 0) vt_error(ERR_KILLHARM_NOAOV);
	    c[cn].CodyQ->lastaovindex = m;
	  } else if(!strcmp(argv[i],"ls")) {
	    c[cn].CodyQ->pertype = PERTYPE_LS;
	    m = -1;
	    for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_LS) m = l;
	    if(m < 0) vt_error(ERR_KILLHARM_NOLS);
	    c[cn].CodyQ->lastlsindex = m;
	  } else if(!strcmp(argv[i],"bls")) {
	    c[cn].CodyQ->pertype = PERTYPE_BLS;
	    m = -1;
	    for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_BLS) m = l;
	    if(m < 0) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyQ bls requires a "
	        "prior -BLS command in the pipeline\n");
	      listcommands(argv[iterm],p);
	    }
	    c[cn].CodyQ->lastblsindex = m;
	  } else if(!strcmp(argv[i],"pdm")) {
	    c[cn].CodyQ->pertype = PERTYPE_PDM;
	    m = -1;
	    for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_PDM) m = l;
	    if(m < 0) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyQ pdm requires a "
	        "prior -PDM command in the pipeline\n");
	      listcommands(argv[iterm],p);
	    }
	    c[cn].CodyQ->lastpdmindex = m;
	  } else if(!strcmp(argv[i],"ftp")) {
	    c[cn].CodyQ->pertype = PERTYPE_FTP;
	    m = -1;
	    for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_FTP) m = l;
	    if(m < 0) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyQ ftp requires a "
	        "prior -FTP command in the pipeline\n");
	      listcommands(argv[iterm],p);
	    }
	    c[cn].CodyQ->lastftpindex = m;
	  } else if(!strcmp(argv[i],"injectharm")) {
	    c[cn].CodyQ->pertype = PERTYPE_INJECTHARM;
	    m = -1;
	    for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_INJECTHARM) m = l;
	    if(m < 0) vt_error(ERR_KILLHARM_NOINJECTHARM);
	    c[cn].CodyQ->lastinjectharmindex = m;
	  } else if(!strcmp(argv[i],"fix")) {
	    c[cn].CodyQ->pertype = PERTYPE_FIX;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    c[cn].CodyQ->fixedperiod = atof(argv[i]);
	    if(c[cn].CodyQ->fixedperiod <= 0.0) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyQ fix period "
	        "'%s' must be > 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].CodyQ->pertype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].CodyQ->linkedcolumn), argv[i], cn);
	  } else if(!strcmp(argv[i],"list")) {
	    int kcol = 0;
	    c[cn].CodyQ->pertype = PERTYPE_SPECIFIED;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
	        i++;
	        if(i >= argc) listcommands(argv[iterm],p);
	        kcol = atoi(argv[i]);
	      } else { i--; }
	    } else { i--; }
	    RegisterDataFromInputList(p,
	                              (void *) (&(c[cn].CodyQ->period)),
	                              VARTOOLS_TYPE_DOUBLE,
	                              1, cn, 0, 0, NULL, kcol,
	                              "CODYQ_PERIOD");
	  } else if(!strcmp(argv[i],"var")) {
	    c[cn].CodyQ->pertype = PERTYPE_VAR;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].CodyQ->fixedperiod_var),
	                                    VARTOOLS_VECTORTYPE_PERSTARDATA,
	                                    VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i],"expr")) {
	    c[cn].CodyQ->pertype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i],
	                        &(c[cn].CodyQ->fixedperiod_expr));
	  } else {
	    listcommands(argv[iterm],p);
	  }

	  /* Required "trendwindow" <"var" v | "expr" e | Wt>. */
	  i++;
	  if(i >= argc || strcmp(argv[i],"trendwindow"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  VT_PARSE_DOUBLE(c[cn].CodyQ, trendwindow, argv, i);
	  if(c[cn].CodyQ->trendwindow_source == VARTOOLS_SOURCE_FIXED &&
	     !(c[cn].CodyQ->trendwindow > 0.0)) {
	    fprintf(stderr,
	      "Error parsing the command-line: -CodyQ trendwindow value "
	      "'%s' must be > 0\n", argv[i]);
	    listcommands(argv[iterm],p);
	  }

	  /* "phasesmooth" <"var" v | "expr" e | f>.  Default 0.25.  When
	     given as a literal it must be in (0, 1]; var/expr values are
	     validated at runtime instead. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"phasesmooth")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].CodyQ, phasesmooth, argv, i);
	    if(c[cn].CodyQ->phasesmooth_source == VARTOOLS_SOURCE_FIXED &&
	       (!(c[cn].CodyQ->phasesmooth > 0.0) || c[cn].CodyQ->phasesmooth > 1.0)) {
	      fprintf(stderr,
	        "Error parsing the command-line: -CodyQ phasesmooth value "
	        "'%s' must be in (0, 1]\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].CodyQ->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].CodyQ->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -structurefunction
       *   "bins" <"log" Nbins | "linear" Nbins | "edges" e1,e2,...,en>
       *   ["lagrange" <"var" v | "expr" e | lagmin>
       *               <"var" v | "expr" e | lagmax>]
       *   ["fitDRW" ["sigma0" <"var" v | "expr" e | S>]
       *             ["tau0"   <"var" v | "expr" e | T>]]
       *   ["save" outdir]
       *   ["maskpoints" maskvar] */
      else if(!strncmp(argv[i],"-structurefunction",18) && strlen(argv[i]) == 18)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_STRUCTUREFUNCTION;
	  if((c[cn].StructureFunction = (_StructureFunction *) malloc(sizeof(_StructureFunction))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  c[cn].StructureFunction->bin_mode = -1;
	  c[cn].StructureFunction->Nbins = 0;
	  c[cn].StructureFunction->user_edges = NULL;
	  c[cn].StructureFunction->estimator = SF_ESTIMATOR_SQUARED;
	  c[cn].StructureFunction->have_lagrange = 0;
	  c[cn].StructureFunction->do_fit_drw = 0;
	  c[cn].StructureFunction->have_sigma0 = 0;
	  c[cn].StructureFunction->have_tau0 = 0;
	  c[cn].StructureFunction->do_save = 0;
	  c[cn].StructureFunction->do_report_in_table = 0;
	  c[cn].StructureFunction->n_report_edges = 0;
	  c[cn].StructureFunction->report_edges = NULL;
	  c[cn].StructureFunction->usemask = 0;
	  c[cn].StructureFunction->maskvar = NULL;
	  c[cn].StructureFunction->outdir[0] = '\0';
	  sprintf(c[cn].StructureFunction->suffix, ".sf");
	  VT_INIT_PARAM(c[cn].StructureFunction, lagmin);
	  VT_INIT_PARAM(c[cn].StructureFunction, lagmax);
	  VT_INIT_PARAM(c[cn].StructureFunction, sigma0);
	  VT_INIT_PARAM(c[cn].StructureFunction, tau0);

	  /* Required: "bins" <"log" Nbins | "linear" Nbins | "edges" e1,...,en> */
	  i++;
	  if(i >= argc || strcmp(argv[i],"bins"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc) listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"log") || !strcmp(argv[i],"linear")) {
	    c[cn].StructureFunction->bin_mode =
	      (!strcmp(argv[i],"log") ? SF_BINS_LOG : SF_BINS_LINEAR);
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(sscanf(argv[i], "%d", &(c[cn].StructureFunction->Nbins)) != 1 ||
	       c[cn].StructureFunction->Nbins < 2) {
	      fprintf(stderr,
		"Error parsing the command-line: -structurefunction bins "
		"Nbins value '%s' must be an integer >= 2\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else if(!strcmp(argv[i],"edges")) {
	    int NE = 1, ie, ke, lentmp = 256, ne_pos = 0;
	    char *tmpstring;
	    double eval, prev;
	    c[cn].StructureFunction->bin_mode = SF_BINS_EDGES;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    /* Count edge values (comma-separated). */
	    for(ie = 0; argv[i][ie] != '\0'; ie++)
	      if(argv[i][ie] == ',') NE++;
	    if(NE < 3) {
	      fprintf(stderr,
		"Error parsing the command-line: -structurefunction bins "
		"edges requires at least 3 comma-separated values (giving "
		">= 2 bins); got '%s'\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	    if((c[cn].StructureFunction->user_edges = (double *) malloc(NE * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    ne_pos = 0;
	    {
	      int i1e = 0, i2e = 0;
	      for(ke = 0; ke < NE; ke++) {
		while(argv[i][i2e] != '\0' && argv[i][i2e] != ',') i2e++;
		if((i2e - i1e + 1) > lentmp) {
		  lentmp = 2*(i2e - i1e + 1);
		  if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
		for(ie = i1e; ie < i2e; ie++) tmpstring[ie - i1e] = argv[i][ie];
		tmpstring[i2e - i1e] = '\0';
		if(sscanf(tmpstring, "%lf", &eval) != 1) {
		  fprintf(stderr,
		    "Error parsing the command-line: -structurefunction "
		    "bins edges: invalid value '%s'\n", tmpstring);
		  listcommands(argv[iterm],p);
		}
		if(!(eval > 0.0)) {
		  fprintf(stderr,
		    "Error parsing the command-line: -structurefunction "
		    "bins edges: value '%s' must be > 0\n", tmpstring);
		  listcommands(argv[iterm],p);
		}
		if(ne_pos > 0) {
		  prev = c[cn].StructureFunction->user_edges[ne_pos - 1];
		  if(!(eval > prev)) {
		    fprintf(stderr,
		      "Error parsing the command-line: -structurefunction "
		      "bins edges values must be strictly increasing (got "
		      "'%g' after '%g')\n", eval, prev);
		    listcommands(argv[iterm],p);
		  }
		}
		c[cn].StructureFunction->user_edges[ne_pos++] = eval;
		i1e = i2e + 1;
		i2e = i2e + 1;
	      }
	    }
	    free(tmpstring);
	    c[cn].StructureFunction->Nbins = NE - 1;
	  } else {
	    fprintf(stderr,
	      "Error parsing the command-line: -structurefunction bins "
	      "mode must be 'log', 'linear', or 'edges' (got '%s')\n",
	      argv[i]);
	    listcommands(argv[iterm],p);
	  }

	  /* "lagrange" <var|expr|lagmin> <var|expr|lagmax>.  Comes
	   * immediately after "bins" since it is part of specifying which
	   * bins to compute. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"lagrange")) {
	    c[cn].StructureFunction->have_lagrange = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].StructureFunction, lagmin, argv, i);
	    if(c[cn].StructureFunction->lagmin_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].StructureFunction->lagmin > 0.0)) {
	      fprintf(stderr,
		"Error parsing the command-line: -structurefunction lagrange "
		"lagmin value '%s' must be > 0\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    VT_PARSE_DOUBLE(c[cn].StructureFunction, lagmax, argv, i);
	    if(c[cn].StructureFunction->lagmin_source == VARTOOLS_SOURCE_FIXED &&
	       c[cn].StructureFunction->lagmax_source == VARTOOLS_SOURCE_FIXED &&
	       !(c[cn].StructureFunction->lagmax > c[cn].StructureFunction->lagmin)) {
	      fprintf(stderr,
		"Error parsing the command-line: -structurefunction lagrange "
		"lagmax value '%s' must be > lagmin\n", argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "estimator" <"squared" | "mad"> */
	  i++;
	  if(i < argc && !strcmp(argv[i],"estimator")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"squared")) {
	      c[cn].StructureFunction->estimator = SF_ESTIMATOR_SQUARED;
	    } else if(!strcmp(argv[i],"mad")) {
	      c[cn].StructureFunction->estimator = SF_ESTIMATOR_MAD;
	    } else {
	      fprintf(stderr,
		"Error parsing the command-line: -structurefunction "
		"estimator must be 'squared' or 'mad' (got '%s')\n",
		argv[i]);
	      listcommands(argv[iterm],p);
	    }
	  } else {
	    i--;
	  }

	  /* "fitDRW" ["sigma0" <var|expr|S>] ["tau0" <var|expr|T>] */
	  i++;
	  if(i < argc && !strcmp(argv[i],"fitDRW")) {
	    c[cn].StructureFunction->do_fit_drw = 1;
	    i++;
	    if(i < argc && !strcmp(argv[i],"sigma0")) {
	      c[cn].StructureFunction->have_sigma0 = 1;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      VT_PARSE_DOUBLE(c[cn].StructureFunction, sigma0, argv, i);
	      if(c[cn].StructureFunction->sigma0_source == VARTOOLS_SOURCE_FIXED &&
		 !(c[cn].StructureFunction->sigma0 > 0.0)) {
		fprintf(stderr,
		  "Error parsing the command-line: -structurefunction fitDRW "
		  "sigma0 value '%s' must be > 0\n", argv[i]);
		listcommands(argv[iterm],p);
	      }
	      i++;
	    }
	    if(i < argc && !strcmp(argv[i],"tau0")) {
	      c[cn].StructureFunction->have_tau0 = 1;
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      VT_PARSE_DOUBLE(c[cn].StructureFunction, tau0, argv, i);
	      if(c[cn].StructureFunction->tau0_source == VARTOOLS_SOURCE_FIXED &&
		 !(c[cn].StructureFunction->tau0 > 0.0)) {
		fprintf(stderr,
		  "Error parsing the command-line: -structurefunction fitDRW "
		  "tau0 value '%s' must be > 0\n", argv[i]);
		listcommands(argv[iterm],p);
	      }
	    } else {
	      i--;
	    }
	  } else {
	    i--;
	  }

	  /* "reportsfvalsintable" e1,e2,...,en
	   * Emit four scalar columns (DT, SF, SIGMA_SF, NPAIRS) per
	   * requested lag value, taken from the SF bin that contains it. */
	  i++;
	  if(i < argc && !strcmp(argv[i],"reportsfvalsintable")) {
	    int NE = 1, ie, ke, lentmp = 256, ne_pos = 0;
	    char *tmpstring;
	    double eval, prev;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    /* Count comma-separated edges. */
	    for(ie = 0; argv[i][ie] != '\0'; ie++)
	      if(argv[i][ie] == ',') NE++;
	    if((c[cn].StructureFunction->report_edges = (double *) malloc(NE * sizeof(double))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    if((tmpstring = (char *) malloc(lentmp * sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    {
	      int i1e = 0, i2e = 0;
	      for(ke = 0; ke < NE; ke++) {
		while(argv[i][i2e] != '\0' && argv[i][i2e] != ',') i2e++;
		if((i2e - i1e + 1) > lentmp) {
		  lentmp = 2*(i2e - i1e + 1);
		  if((tmpstring = (char *) realloc(tmpstring, lentmp*sizeof(char))) == NULL)
		    vt_error(ERR_MEMALLOC);
		}
		for(ie = i1e; ie < i2e; ie++) tmpstring[ie - i1e] = argv[i][ie];
		tmpstring[i2e - i1e] = '\0';
		if(sscanf(tmpstring, "%lf", &eval) != 1) {
		  fprintf(stderr,
		    "Error parsing the command-line: -structurefunction "
		    "reportsfvalsintable: invalid lag value '%s'\n", tmpstring);
		  listcommands(argv[iterm],p);
		}
		if(!(eval > 0.0)) {
		  fprintf(stderr,
		    "Error parsing the command-line: -structurefunction "
		    "reportsfvalsintable: lag value '%s' must be > 0\n",
		    tmpstring);
		  listcommands(argv[iterm],p);
		}
		if(ne_pos > 0) {
		  prev = c[cn].StructureFunction->report_edges[ne_pos - 1];
		  if(!(eval > prev)) {
		    fprintf(stderr,
		      "Error parsing the command-line: -structurefunction "
		      "reportsfvalsintable lag values must be strictly "
		      "increasing (got '%g' after '%g')\n", eval, prev);
		    listcommands(argv[iterm],p);
		  }
		}
		c[cn].StructureFunction->report_edges[ne_pos++] = eval;
		i1e = i2e + 1;
		i2e = i2e + 1;
	      }
	    }
	    free(tmpstring);
	    c[cn].StructureFunction->n_report_edges = NE;
	    c[cn].StructureFunction->do_report_in_table = 1;
	  } else {
	    i--;
	  }

	  /* "save" outdir */
	  i++;
	  if(i < argc && !strcmp(argv[i],"save")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    sprintf(c[cn].StructureFunction->outdir, "%s", argv[i]);
	    c[cn].StructureFunction->do_save = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i],"maskpoints")) {
	    c[cn].StructureFunction->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
	                                    &(c[cn].StructureFunction->maskvar),
	                                    VARTOOLS_VECTORTYPE_LC,
	                                    VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -aov ["Nbin" Nbin] minp maxp subsample finetune Npeaks operiodogram [outdir] [\"whiten\"] [\"clip\" clip clipiter] [\"uselog\"] [\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\" | \"fix\" period | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum>>] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-aov",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_AOV;
	  if((c[cn].Aov = (_Aov *) malloc(sizeof(_Aov))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"Nbin"))
		{
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Aov->Nbin_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->Nbin_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Aov->Nbin_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Aov->Nbin_expr));
		  }
		  else {
		    c[cn].Aov->Nbin_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Aov->Nbin = atoi(argv[i]);
		  }
		}
	      else
		{
		  c[cn].Aov->Nbin_source = VARTOOLS_SOURCE_FIXED;
		  c[cn].Aov->Nbin = 0;
		  i--;
		}


	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"var")) {
		c[cn].Aov->minp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->minp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      }
	      else if(!strcmp(argv[i],"expr")) {
		c[cn].Aov->minp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Aov->minp_expr));
	      }
	      else {
		c[cn].Aov->minp_source = VARTOOLS_SOURCE_FIXED;
		c[cn].Aov->minp = atof(argv[i]);
	      }
	    }
	  else
	    listcommands(argv[iterm],p);


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Aov->maxp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->maxp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Aov->maxp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Aov->maxp_expr));
	  }
	  else {
	    c[cn].Aov->maxp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Aov->maxp = atof(argv[i]);
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Aov->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->subsample_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Aov->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Aov->subsample_expr));
	  }
	  else {
	    c[cn].Aov->subsample_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Aov->subsample = atof(argv[i]);
	  }


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Aov->finetune_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->finetune_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Aov->finetune_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Aov->finetune_expr));
	  }
	  else {
	    c[cn].Aov->finetune_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Aov->finetune = atof(argv[i]);
	  }

	  i++;
	  if(i < argc)
	    c[cn].Aov->Npeaks = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Aov->operiodogram = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Aov->operiodogram)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Aov->outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  sprintf(c[cn].Aov->suffix,".aov");
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"whiten",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Aov->whiten = 1;
		}
	      else
		{
		  i--;
		  c[cn].Aov->whiten = 0;
		}
	    }
	  else
	    {
	      i--;
	      c[cn].Aov->whiten = 0;
	    }

	  c[cn].Aov->clip = 5.0;
	  c[cn].Aov->clipiter = 1;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"clip",4) && strlen(argv[i]) == 4)
		{
		  i++;
		  if(i < argc)
		    c[cn].Aov->clip = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Aov->clipiter = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].Aov->uselog = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"uselog",6) && strlen(argv[i]) == 6)
		c[cn].Aov->uselog = 1;
	      else
		i--;
	    }
	  else
	    i--;

	  c[cn].Aov->fixperiodSNR = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"fixperiodSNR",12) && strlen(argv[i]) == 12)
		{
		  c[cn].Aov->fixperiodSNR = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_AOV;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOAOV);
			  else
			    c[cn].Aov->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_LS;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_LS)
				m = l;
			    }
			  if(m < 0 || m == cn)
			    vt_error(ERR_KILLHARM_NOLS);
			  else
			    c[cn].Aov->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"injectharm",10) && strlen(argv[i]) == 10)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_INJECTHARM;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_INJECTHARM)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOINJECTHARM);
			  else
			    c[cn].Aov->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    {
			      c[cn].Aov->fixperiodSNR_fixedperiod = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_FIXCOLUMN;
			  i++;
			  if(i < argc)
			    increaselinkedcols(p, &(c[cn].Aov->fixperiodSNR_linkedcolumn), argv[i], cn);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Aov->fixperiodSNR_pertype = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].Aov->fixperiodSNR_periods)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "AOV_FIXPERIODSNR_PERIOD");
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].Aov->reportharmonics = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"reportharmonics"))
		c[cn].Aov->reportharmonics = 1;
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].Aov->usemask = 0;
	  c[cn].Aov->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Aov->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Aov->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else
	    i--;
	  cn++;
	}

      /* -PDM <"step" | "linterp">
              ["Nbin" <"var" Nbinvar | "expr" Nbinexpr | Nbin>]
              <"var" minpvar | "expr" minpexpr | minp>
              <"var" maxpvar | "expr" maxpexpr | maxp>
              <"var" subsamplevar | "expr" subsampleexpr | subsample>
              <"var" finetunevar | "expr" finetuneexpr | finetune>
              Npeaks operiodogram [outdir]
              ["clip" clip clipiter] ["noerr"]                                 */
      else if(!strncmp(argv[i],"-PDM",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_PDM;
	  if((c[cn].Pdm = (_PDM *) malloc(sizeof(_PDM))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  memset(c[cn].Pdm, 0, sizeof(_PDM));
	  c[cn].Pdm->useerr = 1;
	  c[cn].Pdm->Nbin = 0;     /* sentinel: use PDM_DEFAULT_NBIN */
	  c[cn].Pdm->Nbin_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->Nc = 1;       /* updated to 2 when variant=multicover */
	  c[cn].Pdm->Nc_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->dphi = 0.05;  /* cuvarbase default for tophat/gauss */
	  c[cn].Pdm->dphi_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->usemask = 0;
	  c[cn].Pdm->maskvar = NULL;
	  c[cn].Pdm->whiten = 0;
	  c[cn].Pdm->bootstrap_Nboot = 0;
	  c[cn].Pdm->minp_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->maxp_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->subsample_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->finetune_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Pdm->clip = 5.0;   /* default 5-sigma iterative clip (matches -aov) */
	  c[cn].Pdm->clipiter = 1;
	  c[cn].Pdm->fixperiodSNR = 0;
	  c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_AOV;
	  c[cn].Pdm->fixperiodSNR_lastaovindex = -1;
	  c[cn].Pdm->fixperiodSNR_fixedperiod = 1.0;
	  c[cn].Pdm->fixperiodSNR_linkedcolumn = NULL;
	  sprintf(c[cn].Pdm->suffix, ".pdm");
	  /* variant token (required) */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "step"))
	    c[cn].Pdm->kind = PDM_KIND_STEP;
	  else if(!strcmp(argv[i], "linterp"))
	    c[cn].Pdm->kind = PDM_KIND_LINTERP;
	  else if(!strcmp(argv[i], "multicover")) {
	    c[cn].Pdm->kind = PDM_KIND_MULTICOVER;
	    c[cn].Pdm->Nc = 2;   /* multicover default per SCz/S78 canonical */
	  }
	  else if(!strcmp(argv[i], "tophat"))
	    c[cn].Pdm->kind = PDM_KIND_TOPHAT;
	  else if(!strcmp(argv[i], "gauss"))
	    c[cn].Pdm->kind = PDM_KIND_GAUSS;
	  else {
	    fprintf(stderr, "-PDM: unrecognised variant '%s' (expected 'step', 'linterp', 'multicover', 'tophat', or 'gauss')\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  /* Optional Nbin (with var/expr/fixed) and -- for multicover -- Nc.
	   * The two keywords are order-independent. */
	  i++;
	  while(i < argc) {
	    if(!strcmp(argv[i], "Nbin")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      if(!strcmp(argv[i], "var")) {
		c[cn].Pdm->Nbin_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->Nbin_var),
						VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
	      }
	      else if(!strcmp(argv[i], "expr")) {
		c[cn].Pdm->Nbin_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->Nbin_expr));
	      }
	      else {
		c[cn].Pdm->Nbin_source = VARTOOLS_SOURCE_FIXED;
		c[cn].Pdm->Nbin = atoi(argv[i]);
	      }
	      i++;
	    }
	    else if(!strcmp(argv[i], "Nc")) {
	      if(c[cn].Pdm->kind != PDM_KIND_MULTICOVER) {
		fprintf(stderr, "-PDM: 'Nc' keyword is only valid with the multicover variant\n");
		listcommands(argv[iterm], p);
	      }
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      if(!strcmp(argv[i], "var")) {
		c[cn].Pdm->Nc_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->Nc_var),
						VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
	      }
	      else if(!strcmp(argv[i], "expr")) {
		c[cn].Pdm->Nc_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->Nc_expr));
	      }
	      else {
		c[cn].Pdm->Nc_source = VARTOOLS_SOURCE_FIXED;
		c[cn].Pdm->Nc = atoi(argv[i]);
	      }
	      i++;
	    }
	    else if(!strcmp(argv[i], "dphi")) {
	      if(c[cn].Pdm->kind != PDM_KIND_TOPHAT && c[cn].Pdm->kind != PDM_KIND_GAUSS) {
		fprintf(stderr, "-PDM: 'dphi' keyword is only valid with the tophat or gauss variants\n");
		listcommands(argv[iterm], p);
	      }
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      if(!strcmp(argv[i], "var")) {
		c[cn].Pdm->dphi_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->dphi_var),
						VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      }
	      else if(!strcmp(argv[i], "expr")) {
		c[cn].Pdm->dphi_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		i++;
		if(i >= argc) listcommands(argv[iterm], p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->dphi_expr));
	      }
	      else {
		c[cn].Pdm->dphi_source = VARTOOLS_SOURCE_FIXED;
		c[cn].Pdm->dphi = atof(argv[i]);
	      }
	      i++;
	    }
	    else
	      break;
	  }
	  /* required positionals with var/expr/fixed dispatch */
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Pdm->minp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->minp_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Pdm->minp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->minp_expr));
	  } else {
	    c[cn].Pdm->minp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Pdm->minp = atof(argv[i]);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Pdm->maxp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->maxp_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Pdm->maxp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->maxp_expr));
	  } else {
	    c[cn].Pdm->maxp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Pdm->maxp = atof(argv[i]);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Pdm->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->subsample_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Pdm->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->subsample_expr));
	  } else {
	    c[cn].Pdm->subsample_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Pdm->subsample = atof(argv[i]);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Pdm->finetune_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->finetune_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Pdm->finetune_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Pdm->finetune_expr));
	  } else {
	    c[cn].Pdm->finetune_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Pdm->finetune = atof(argv[i]);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].Pdm->Npeaks = atoi(argv[i]); i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].Pdm->operiodogram = atoi(argv[i]);
	  if(c[cn].Pdm->operiodogram) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    sprintf(c[cn].Pdm->outdir, "%s", argv[i]);
	  }
	  /* Trailing keyword options.  Strict canonical order, each keyword
	   * optional but accepted at most once -- mirrors the pattern used
	   * by -aov.  The token is consumed only if it matches; otherwise
	   * the parser falls through to the next keyword check with i
	   * decremented so the token is re-evaluated. */

	  /* "clip" cf ci */
	  i++;
	  if(i < argc && !strcmp(argv[i], "clip")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Pdm->clip = atof(argv[i]);
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Pdm->clipiter = atoi(argv[i]);
	  } else {
	    i--;
	  }

	  /* "noerr" */
	  i++;
	  if(i < argc && !strcmp(argv[i], "noerr")) {
	    c[cn].Pdm->useerr = 0;
	  } else {
	    i--;
	  }

	  /* "whiten" */
	  i++;
	  if(i < argc && !strcmp(argv[i], "whiten")) {
	    c[cn].Pdm->whiten = 1;
	  } else {
	    i--;
	  }

	  /* "fixperiodSNR" <"aov" | "ls" | "pdm" | "injectharm" | "fix" P
	   *                 | "list" ["column" col] | "fixcolumn" <name|num>> */
	  i++;
	  if(i < argc && !strcmp(argv[i], "fixperiodSNR")) {
	    c[cn].Pdm->fixperiodSNR = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "aov")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_AOV;
	      m = -1;
	      for(l = 0; l < cn; l++)
		if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV) m = l;
	      if(m < 0) {
		fprintf(stderr, "-PDM fixperiodSNR aov: no prior -aov / -aov_harm command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Pdm->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "ls")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_LS;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_LS) m = l;
	      if(m < 0) {
		fprintf(stderr, "-PDM fixperiodSNR ls: no prior -LS command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Pdm->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "pdm")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_PDM;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_PDM) m = l;
	      if(m < 0) {
		fprintf(stderr, "-PDM fixperiodSNR pdm: no prior -PDM command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Pdm->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "injectharm")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_INJECTHARM;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_INJECTHARM) m = l;
	      if(m < 0) {
		fprintf(stderr, "-PDM fixperiodSNR injectharm: no prior -Injectharm command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Pdm->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "fix")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_FIX;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      c[cn].Pdm->fixperiodSNR_fixedperiod = atof(argv[i]);
	    }
	    else if(!strcmp(argv[i], "list")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_SPECIFIED;
	      k = 0;
	      i++;
	      if(i < argc) {
		if(!strncmp(argv[i], "column", 6) && strlen(argv[i]) == 6) {
		  i++;
		  if(i < argc) k = atoi(argv[i]);
		  else listcommands(argv[iterm], p);
		} else i--;
	      } else i--;
	      RegisterDataFromInputList(p,
					(void *) (&(c[cn].Pdm->fixperiodSNR_periods)),
					VARTOOLS_TYPE_DOUBLE,
					1, cn, 0, 0, NULL, k,
					"PDM_FIXPERIODSNR_PERIOD");
	    }
	    else if(!strcmp(argv[i], "fixcolumn")) {
	      c[cn].Pdm->fixperiodSNR_pertype = PERTYPE_FIXCOLUMN;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      increaselinkedcols(p, &(c[cn].Pdm->fixperiodSNR_linkedcolumn), argv[i], cn);
	    }
	    else {
	      fprintf(stderr, "-PDM fixperiodSNR: unrecognised source '%s' (expected aov/ls/pdm/injectharm/fix/list/fixcolumn)\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  /* "bootstrap" Nboot */
	  i++;
	  if(i < argc && !strcmp(argv[i], "bootstrap")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Pdm->bootstrap_Nboot = atoi(argv[i]);
	    if(c[cn].Pdm->bootstrap_Nboot < 1) {
	      fprintf(stderr, "-PDM: bootstrap Nboot must be >= 1\n");
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  /* "reportharmonics" */
	  c[cn].Pdm->reportharmonics = 0;
	  i++;
	  if(i < argc && !strcmp(argv[i], "reportharmonics")) {
	    c[cn].Pdm->reportharmonics = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i], "maskpoints")) {
	    c[cn].Pdm->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Pdm->maskvar),
					    VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }

	  cn++;
	}

      /* -FTP "file" template_file
              <"var" minpvar | "expr" minpexpr | minp>
              <"var" maxpvar | "expr" maxpexpr | maxp>
              <"var" subsamplevar | "expr" subsampleexpr | subsample>
              <"var" finetunevar | "expr" finetuneexpr | finetune>
              Npeaks operiodogram [outdir]
              ["noerr"] ["posamponly"]
       Phase A scope: single-file template only; no clip/whiten/fixperiodSNR/
       bootstrap/maskpoints (Phases C-D).  noerr and posamponly are the only
       trailing keywords; canonical strict order. */
      else if(!strncmp(argv[i],"-FTP",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_FTP;
	  if((c[cn].Ftp = (_FTP *) malloc(sizeof(_FTP))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  memset(c[cn].Ftp, 0, sizeof(_FTP));
	  c[cn].Ftp->useerr = 1;
	  c[cn].Ftp->sums_mode = 2;       /* FTP_SUMS_AUTO: NFFT if compiled, else direct */
	  c[cn].Ftp->method = 3;          /* FTP_METHOD_AUTO: poly if H<=4 else brute */
	  c[cn].Ftp->clip = 5.0;          /* 5-sigma iterative clip; matches -PDM / -aov */
	  c[cn].Ftp->clipiter = 1;
	  c[cn].Ftp->usemask = 0;
	  c[cn].Ftp->maskvar = NULL;
	  c[cn].Ftp->allow_neg_amp = 1;       /* default: report flag, do not reject */
	  c[cn].Ftp->minp_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Ftp->maxp_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Ftp->subsample_source = VARTOOLS_SOURCE_FIXED;
	  c[cn].Ftp->finetune_source = VARTOOLS_SOURCE_FIXED;
	  sprintf(c[cn].Ftp->suffix, ".ftp");

	  /* Required template source.
	   *   "file" PATH                                      -> Phase A
	   *   "fitlc" lc_path <"ascii" t_col mag_col err_col
	   *                    | "fits" t_name mag_name err_name>
	   *           Nharm period                             -> Phase B.1
	   * Additional sources (filelist, inline) arrive in subsequent phases.
	   */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "file")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Ftp->template_path = strdup(argv[i]);
	    c[cn].Ftp->H = ftp_load_template_file(argv[i],
	                                           &(c[cn].Ftp->cn),
	                                           &(c[cn].Ftp->sn));
	    if(c[cn].Ftp->H <= 0) {
	      /* ftp_load_template_file already wrote a diagnostic. */
	      listcommands(argv[iterm], p);
	    }
	  } else if(!strcmp(argv[i], "fitlc")) {
	    char *lc_path, *format, *t_col_str, *mag_col_str, *err_col_str;
	    int   Nharm;
	    double period_lit;
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    lc_path = argv[i];
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    format = argv[i];
	    if(strcmp(format, "ascii") != 0 && strcmp(format, "fits") != 0) {
	      fprintf(stderr, "-FTP fitlc: format must be 'ascii' or 'fits'; got '%s'\n", format);
	      listcommands(argv[iterm], p);
	    }
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    t_col_str = argv[i];
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    mag_col_str = argv[i];
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    err_col_str = argv[i];
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    Nharm = atoi(argv[i]);
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    period_lit = atof(argv[i]);
	    /* Build a synthetic template_path tag for diagnostics. */
	    {
	      char buf[MAXLEN];
	      snprintf(buf, sizeof(buf), "fitlc:%s@P=%.10g[H=%d]", lc_path, period_lit, Nharm);
	      c[cn].Ftp->template_path = strdup(buf);
	    }
	    c[cn].Ftp->H = ftp_load_template_fitlc(lc_path, format,
	                                            t_col_str, mag_col_str, err_col_str,
	                                            Nharm, period_lit,
	                                            &(c[cn].Ftp->cn),
	                                            &(c[cn].Ftp->sn));
	    if(c[cn].Ftp->H <= 0) {
	      /* ftp_load_template_fitlc already wrote a diagnostic. */
	      listcommands(argv[iterm], p);
	    }
	  } else if(!strcmp(argv[i], "inline")) {
	    int Nharm_in, H_in, kk;
	    i++; if(i >= argc) listcommands(argv[iterm], p);
	    Nharm_in = atoi(argv[i]);
	    if(Nharm_in < 0) {
	      fprintf(stderr, "-FTP inline: Nharm must be >= 0 (Nharm counts harmonics above "
	                      "the fundamental; Nharm=0 fits only the fundamental); got %d\n", Nharm_in);
	      listcommands(argv[iterm], p);
	    }
	    H_in = Nharm_in + 1;
	    c[cn].Ftp->H = H_in;
	    c[cn].Ftp->inline_mode = 1;
	    c[cn].Ftp->cn        = (double *) malloc(H_in * sizeof(double));
	    c[cn].Ftp->sn        = (double *) malloc(H_in * sizeof(double));
	    c[cn].Ftp->cn_source = (int *) malloc(H_in * sizeof(int));
	    c[cn].Ftp->sn_source = (int *) malloc(H_in * sizeof(int));
	    c[cn].Ftp->cn_var    = (_Variable **)   calloc(H_in, sizeof(_Variable *));
	    c[cn].Ftp->sn_var    = (_Variable **)   calloc(H_in, sizeof(_Variable *));
	    c[cn].Ftp->cn_expr   = (_Expression **) calloc(H_in, sizeof(_Expression *));
	    c[cn].Ftp->sn_expr   = (_Expression **) calloc(H_in, sizeof(_Expression *));
	    c[cn].Ftp->cn_lit    = (double *) calloc(H_in, sizeof(double));
	    c[cn].Ftp->sn_lit    = (double *) calloc(H_in, sizeof(double));
	    if(c[cn].Ftp->cn == NULL || c[cn].Ftp->sn == NULL ||
	       c[cn].Ftp->cn_source == NULL || c[cn].Ftp->sn_source == NULL ||
	       c[cn].Ftp->cn_var == NULL || c[cn].Ftp->sn_var == NULL ||
	       c[cn].Ftp->cn_expr == NULL || c[cn].Ftp->sn_expr == NULL ||
	       c[cn].Ftp->cn_lit == NULL || c[cn].Ftp->sn_lit == NULL)
	      vt_error(ERR_MEMALLOC);
	    {
	      char buf[MAXLEN];
	      snprintf(buf, sizeof(buf), "inline[Nharm=%d,H=%d]", Nharm_in, H_in);
	      c[cn].Ftp->template_path = strdup(buf);
	    }
	    /* Read 2*H_in coefficient specs in order: c_1, s_1, c_2, s_2, ..., c_H, s_H.
	     * Each spec is one of: literal float, "var" varname, "expr" expr_string. */
	    for(kk = 0; kk < H_in; kk++) {
	      /* c_{kk+1} */
	      i++; if(i >= argc) listcommands(argv[iterm], p);
	      if(!strcmp(argv[i], "var")) {
	        c[cn].Ftp->cn_source[kk] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	        i++; if(i >= argc) listcommands(argv[iterm], p);
	        parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->cn_var[kk]),
	                                         VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      } else if(!strcmp(argv[i], "expr")) {
	        c[cn].Ftp->cn_source[kk] = VARTOOLS_SOURCE_EVALEXPRESSION;
	        i++; if(i >= argc) listcommands(argv[iterm], p);
	        parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->cn_expr[kk]));
	      } else {
	        c[cn].Ftp->cn_source[kk] = VARTOOLS_SOURCE_FIXED;
	        c[cn].Ftp->cn_lit[kk] = atof(argv[i]);
	      }
	      /* s_{kk+1} */
	      i++; if(i >= argc) listcommands(argv[iterm], p);
	      if(!strcmp(argv[i], "var")) {
	        c[cn].Ftp->sn_source[kk] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	        i++; if(i >= argc) listcommands(argv[iterm], p);
	        parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->sn_var[kk]),
	                                         VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      } else if(!strcmp(argv[i], "expr")) {
	        c[cn].Ftp->sn_source[kk] = VARTOOLS_SOURCE_EVALEXPRESSION;
	        i++; if(i >= argc) listcommands(argv[iterm], p);
	        parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->sn_expr[kk]));
	      } else {
	        c[cn].Ftp->sn_source[kk] = VARTOOLS_SOURCE_FIXED;
	        c[cn].Ftp->sn_lit[kk] = atof(argv[i]);
	      }
	    }
	  } else if(!strcmp(argv[i], "filelist")) {
	    int kcol = 0;
	    c[cn].Ftp->filelist_mode = 1;
	    c[cn].Ftp->H = 0;       /* unknown until first LC's template is loaded */
	    c[cn].Ftp->cn = NULL;
	    c[cn].Ftp->sn = NULL;
	    /* Optional "column" colnum (mirrors -fixperiodSNR list column pattern). */
	    i++;
	    if(i < argc && !strncmp(argv[i], "column", 6) && strlen(argv[i]) == 6) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      kcol = atoi(argv[i]);
	      /* i now at the column number; outer i++ moves to the next positional. */
	    } else {
	      /* No "column" keyword; rewind so the outer i++ moves to the next positional. */
	      i--;
	    }
	    {
	      char buf[MAXLEN];
	      snprintf(buf, sizeof(buf), "filelist[column=%d]", kcol);
	      c[cn].Ftp->template_path = strdup(buf);
	    }
	    RegisterDataFromInputList(p,
	                              (void *) (&(c[cn].Ftp->template_filenames)),
	                              VARTOOLS_TYPE_STRING,
	                              0, cn, 0, 0, NULL, kcol,
	                              "FTP_TEMPLATE_FILE");
	  } else {
	    fprintf(stderr, "-FTP: expected template source 'file', 'fitlc', 'inline', "
	                    "or 'filelist' (got '%s')\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }

	  /* required positional: minp */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Ftp->minp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->minp_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Ftp->minp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->minp_expr));
	  } else {
	    c[cn].Ftp->minp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ftp->minp = atof(argv[i]);
	  }
	  /* required positional: maxp */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Ftp->maxp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->maxp_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Ftp->maxp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->maxp_expr));
	  } else {
	    c[cn].Ftp->maxp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ftp->maxp = atof(argv[i]);
	  }
	  /* required positional: subsample */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Ftp->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->subsample_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Ftp->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->subsample_expr));
	  } else {
	    c[cn].Ftp->subsample_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ftp->subsample = atof(argv[i]);
	  }
	  /* required positional: finetune */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].Ftp->finetune_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->finetune_var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].Ftp->finetune_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ftp->finetune_expr));
	  } else {
	    c[cn].Ftp->finetune_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ftp->finetune = atof(argv[i]);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].Ftp->Npeaks = atoi(argv[i]); i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].Ftp->operiodogram = atoi(argv[i]);
	  if(c[cn].Ftp->operiodogram) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    sprintf(c[cn].Ftp->outdir, "%s", argv[i]);
	  }

	  /* Canonical strict-order trailing keywords (mirrors -aov / -PDM):
	   *   clip / noerr / posamponly / maskpoints / method / sums
	   * Each block uses the i++/i-- rewind pattern so unrecognised tokens
	   * fall through to the next keyword's slot, eventually hitting the
	   * main parser which rejects them.  Strict ordering means a wrong
	   * order is rejected, and each keyword can only appear once. */

	  /* "clip" cf ci */
	  i++;
	  if(i < argc && !strcmp(argv[i], "clip")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Ftp->clip = atof(argv[i]);
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Ftp->clipiter = atoi(argv[i]);
	  } else {
	    i--;
	  }

	  /* "noerr" */
	  i++;
	  if(i < argc && !strcmp(argv[i], "noerr")) {
	    c[cn].Ftp->useerr = 0;
	  } else {
	    i--;
	  }

	  /* "posamponly" -- reject negative-amplitude solutions instead of just flagging */
	  i++;
	  if(i < argc && !strcmp(argv[i], "posamponly")) {
	    c[cn].Ftp->allow_neg_amp = 0;
	  } else {
	    i--;
	  }

	  /* "whiten" -- iterative pre-whitening between peaks via FTP-template subtraction */
	  i++;
	  if(i < argc && !strcmp(argv[i], "whiten")) {
	    c[cn].Ftp->whiten = 1;
	  } else {
	    i--;
	  }

	  /* "fixperiodSNR" <"aov" | "ls" | "pdm" | "ftp" | "injectharm" | "fix" P
	   *                 | "list" ["column" col] | "fixcolumn" <name|num>> */
	  i++;
	  if(i < argc && !strcmp(argv[i], "fixperiodSNR")) {
	    c[cn].Ftp->fixperiodSNR = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "aov")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_AOV;
	      m = -1;
	      for(l = 0; l < cn; l++)
		if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV) m = l;
	      if(m < 0) {
		fprintf(stderr, "-FTP fixperiodSNR aov: no prior -aov / -aov_harm command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Ftp->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "ls")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_LS;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_LS) m = l;
	      if(m < 0) {
		fprintf(stderr, "-FTP fixperiodSNR ls: no prior -LS command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Ftp->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "pdm")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_PDM;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_PDM) m = l;
	      if(m < 0) {
		fprintf(stderr, "-FTP fixperiodSNR pdm: no prior -PDM command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Ftp->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "ftp")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_FTP;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_FTP) m = l;
	      if(m < 0) {
		fprintf(stderr, "-FTP fixperiodSNR ftp: no prior -FTP command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Ftp->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "injectharm")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_INJECTHARM;
	      m = -1;
	      for(l = 0; l < cn; l++) if(c[l].cnum == CNUM_INJECTHARM) m = l;
	      if(m < 0) {
		fprintf(stderr, "-FTP fixperiodSNR injectharm: no prior -Injectharm command found\n");
		listcommands(argv[iterm], p);
	      }
	      c[cn].Ftp->fixperiodSNR_lastaovindex = m;
	    }
	    else if(!strcmp(argv[i], "fix")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_FIX;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      c[cn].Ftp->fixperiodSNR_fixedperiod = atof(argv[i]);
	    }
	    else if(!strcmp(argv[i], "list")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_SPECIFIED;
	      k = 0;
	      i++;
	      if(i < argc) {
		if(!strncmp(argv[i], "column", 6) && strlen(argv[i]) == 6) {
		  i++;
		  if(i < argc) k = atoi(argv[i]);
		  else listcommands(argv[iterm], p);
		} else i--;
	      } else i--;
	      RegisterDataFromInputList(p,
					(void *) (&(c[cn].Ftp->fixperiodSNR_periods)),
					VARTOOLS_TYPE_DOUBLE,
					1, cn, 0, 0, NULL, k,
					"FTP_FIXPERIODSNR_PERIOD");
	    }
	    else if(!strcmp(argv[i], "fixcolumn")) {
	      c[cn].Ftp->fixperiodSNR_pertype = PERTYPE_FIXCOLUMN;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      increaselinkedcols(p, &(c[cn].Ftp->fixperiodSNR_linkedcolumn), argv[i], cn);
	    }
	    else {
	      fprintf(stderr, "-FTP fixperiodSNR: unrecognised source '%s' "
	                      "(expected aov/ls/pdm/ftp/injectharm/fix/list/fixcolumn)\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  /* "bootstrap" Nboot -- empirical FAP via Nboot shuffled-LC trials */
	  i++;
	  if(i < argc && !strcmp(argv[i], "bootstrap")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].Ftp->bootstrap_Nboot = atoi(argv[i]);
	    if(c[cn].Ftp->bootstrap_Nboot < 1) {
	      fprintf(stderr, "-FTP bootstrap: Nboot must be >= 1; got %d\n",
	              c[cn].Ftp->bootstrap_Nboot);
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  /* "reportharmonics" */
	  c[cn].Ftp->reportharmonics = 0;
	  i++;
	  if(i < argc && !strcmp(argv[i], "reportharmonics")) {
	    c[cn].Ftp->reportharmonics = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar -- exclude points with maskvar <= VARTOOLS_MASK_TINY */
	  i++;
	  if(i < argc && !strcmp(argv[i], "maskpoints")) {
	    c[cn].Ftp->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ftp->maskvar),
	                                     VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }

	  /* "method" <brute | poly | verify> -- per-frequency solver choice.
	   * Default brute (Phase A correctness).  poly = pyftp-style polynomial
	   * root-finding (with the corrected p^2 - (1-b^2)*q^2 polynomial).
	   * verify = compute both and report max |P_poly - P_brute| per LC. */
	  i++;
	  if(i < argc && !strcmp(argv[i], "method")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "brute"))       c[cn].Ftp->method = 0;
	    else if(!strcmp(argv[i], "poly"))   c[cn].Ftp->method = 1;
	    else if(!strcmp(argv[i], "verify")) c[cn].Ftp->method = 2;
	    else if(!strcmp(argv[i], "auto"))   c[cn].Ftp->method = 3;
	    else {
	      fprintf(stderr, "-FTP: 'method' must be 'brute', 'poly', 'verify', or 'auto'; got '%s'\n",
	              argv[i]);
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  /* "sums" <auto | direct | nfft> -- per-LC summation strategy.  Default
	   * (no 'sums' keyword, or explicit 'auto') is NFFT when vartools was
	   * built with --with-nfft, else direct.  NFFT batches the summations
	   * across all frequencies in one pass, ~4x faster than per-frequency
	   * direct loops at N=10000. */
	  i++;
	  if(i < argc && !strcmp(argv[i], "sums")) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "auto"))      c[cn].Ftp->sums_mode = 2;
	    else if(!strcmp(argv[i], "direct"))    c[cn].Ftp->sums_mode = 0;
	    else if(!strcmp(argv[i], "nfft")) c[cn].Ftp->sums_mode = 1;
	    else {
	      fprintf(stderr, "-FTP: 'sums' must be 'auto', 'direct', or 'nfft'; got '%s'\n", argv[i]);
	      listcommands(argv[iterm], p);
	    }
	  } else {
	    i--;
	  }

	  cn++;
	}

      /* -matchedfilter
       *   template <name> <named-template-params...> support_halfwidth
       *   mode <window>
       *   signs <both | positive | negative>
       *   Npeaks omatchfile [outdir]
       *   ["min_separation" sep]
       *   ["whiten"]
       *   ["maskpoints" maskvar]
       *
       * Phase A scope: named templates only; mode = window only; trailing
       * keywords in strict canonical order min_separation -> whiten ->
       * maskpoints.  "expr" / "file" template-source modes and "mode nfft"
       * are deferred to a follow-on phase. */
      else if(!strncmp(argv[i],"-matchedfilter",14) && strlen(argv[i]) == 14)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_MATCHEDFILTER;
	  if((c[cn].MatchedFilter = (_MatchedFilter *) malloc(sizeof(_MatchedFilter))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  memset(c[cn].MatchedFilter, 0, sizeof(_MatchedFilter));
	  c[cn].MatchedFilter->whiten = 0;
	  c[cn].MatchedFilter->usemask = 0;
	  c[cn].MatchedFilter->maskvar = NULL;
	  c[cn].MatchedFilter->min_sep_given = 0;
	  c[cn].MatchedFilter->mode = MF_MODE_WINDOW;
	  c[cn].MatchedFilter->signs = MF_SIGNS_BOTH;
	  sprintf(c[cn].MatchedFilter->suffix, ".mf");

	  /* Required: "template" keyword + variant name. */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(strcmp(argv[i], "template")) {
	    fprintf(stderr, "-matchedfilter: expected 'template' keyword, got '%s'\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if      (!strcmp(argv[i], "exp"))       { c[cn].MatchedFilter->kind = MF_TPL_EXP;       c[cn].MatchedFilter->nparams = 1; }
	  else if (!strcmp(argv[i], "doubleexp")) { c[cn].MatchedFilter->kind = MF_TPL_DOUBLEEXP; c[cn].MatchedFilter->nparams = 2; }
	  else if (!strcmp(argv[i], "flare"))     { c[cn].MatchedFilter->kind = MF_TPL_FLARE;     c[cn].MatchedFilter->nparams = 1; }
	  else if (!strcmp(argv[i], "gauss"))     { c[cn].MatchedFilter->kind = MF_TPL_GAUSS;     c[cn].MatchedFilter->nparams = 1; }
	  else if (!strcmp(argv[i], "box"))       { c[cn].MatchedFilter->kind = MF_TPL_BOX;       c[cn].MatchedFilter->nparams = 1; }
	  else if (!strcmp(argv[i], "triangle"))  { c[cn].MatchedFilter->kind = MF_TPL_TRIANGLE;  c[cn].MatchedFilter->nparams = 1; }
	  else if (!strcmp(argv[i], "trap"))      { c[cn].MatchedFilter->kind = MF_TPL_TRAP;      c[cn].MatchedFilter->nparams = 3; }
	  else if (!strcmp(argv[i], "file")) {
	    c[cn].MatchedFilter->kind = MF_TPL_FILE;
	    c[cn].MatchedFilter->nparams = 0;
	    /* Next token is the template file path; load it once here. */
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    c[cn].MatchedFilter->file_path = strdup(argv[i]);
	    if(c[cn].MatchedFilter->file_path == NULL) vt_error(ERR_MEMALLOC);
	    if(mf_load_template_file(c[cn].MatchedFilter->file_path,
	                             &(c[cn].MatchedFilter->file_N),
	                             &(c[cn].MatchedFilter->file_t),
	                             &(c[cn].MatchedFilter->file_g)) != 0) {
	      /* mf_load_template_file already wrote a clear error message. */
	      listcommands(argv[iterm], p);
	    }
	  }
	  else if (!strcmp(argv[i], "expr")) {
	    c[cn].MatchedFilter->kind = MF_TPL_EXPR;
	    c[cn].MatchedFilter->nparams = 0;
	    /* Optional 'varname NAME' before the required expression string.
	     * Default is 's'.  Mirrors fourierfilter's filterexpr-varname idiom. */
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "varname")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      c[cn].MatchedFilter->expr_varname = strdup(argv[i]);
	      if(c[cn].MatchedFilter->expr_varname == NULL) vt_error(ERR_MEMALLOC);
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	    } else {
	      c[cn].MatchedFilter->expr_varname = strdup("s");
	      if(c[cn].MatchedFilter->expr_varname == NULL) vt_error(ERR_MEMALLOC);
	    }
	    c[cn].MatchedFilter->expr_string = strdup(argv[i]);
	    if(c[cn].MatchedFilter->expr_string == NULL) vt_error(ERR_MEMALLOC);
	  }
	  else {
	    fprintf(stderr, "-matchedfilter: unrecognised template variant '%s'\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  /* Per-template required scalars, each with <"var" v | "expr" e | val>. */
	  int pk;
	  for(pk = 0; pk < c[cn].MatchedFilter->nparams; pk++) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "var")) {
	      c[cn].MatchedFilter->p[pk].source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i],
					      &(c[cn].MatchedFilter->p[pk].var),
					      VARTOOLS_VECTORTYPE_PERSTARDATA,
					      VARTOOLS_TYPE_DOUBLE);
	    } else if(!strcmp(argv[i], "expr")) {
	      c[cn].MatchedFilter->p[pk].source = VARTOOLS_SOURCE_EVALEXPRESSION;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MatchedFilter->p[pk].expr));
	    } else {
	      c[cn].MatchedFilter->p[pk].source = VARTOOLS_SOURCE_FIXED;
	      c[cn].MatchedFilter->p[pk].fixed = atof(argv[i]);
	    }
	  }
	  /* Required: support_halfwidth (var/expr/fixed). */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "var")) {
	    c[cn].MatchedFilter->support.source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
					    &(c[cn].MatchedFilter->support.var),
					    VARTOOLS_VECTORTYPE_PERSTARDATA,
					    VARTOOLS_TYPE_DOUBLE);
	  } else if(!strcmp(argv[i], "expr")) {
	    c[cn].MatchedFilter->support.source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MatchedFilter->support.expr));
	  } else {
	    c[cn].MatchedFilter->support.source = VARTOOLS_SOURCE_FIXED;
	    c[cn].MatchedFilter->support.fixed = atof(argv[i]);
	  }
	  /* Required: "mode" <window>.  Reserved for nfft in a follow-on phase. */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(strcmp(argv[i], "mode")) {
	    fprintf(stderr, "-matchedfilter: expected 'mode' keyword, got '%s'\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(!strcmp(argv[i], "window"))
	    c[cn].MatchedFilter->mode = MF_MODE_WINDOW;
	  else if(!strcmp(argv[i], "nfft")) {
#ifdef HAVE_NFFT3
	    c[cn].MatchedFilter->mode = MF_MODE_NFFT;
#else
	    fprintf(stderr, "-matchedfilter: 'mode nfft' requires vartools built with libnfft3 + libfftw3 (configure with --with-nfft)\n");
	    listcommands(argv[iterm], p);
#endif
	  } else {
	    fprintf(stderr, "-matchedfilter: 'mode' must be 'window' or 'nfft' (got '%s')\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  /* Required: "signs" <both | positive | negative>. */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if(strcmp(argv[i], "signs")) {
	    fprintf(stderr, "-matchedfilter: expected 'signs' keyword, got '%s'\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  if      (!strcmp(argv[i], "both"))     c[cn].MatchedFilter->signs = MF_SIGNS_BOTH;
	  else if (!strcmp(argv[i], "positive")) c[cn].MatchedFilter->signs = MF_SIGNS_POSITIVE;
	  else if (!strcmp(argv[i], "negative")) c[cn].MatchedFilter->signs = MF_SIGNS_NEGATIVE;
	  else {
	    fprintf(stderr, "-matchedfilter: 'signs' must be 'both', 'positive', or 'negative' (got '%s')\n", argv[i]);
	    listcommands(argv[iterm], p);
	  }
	  /* Required: Npeaks and omatchfile.  outdir if omatchfile==1. */
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].MatchedFilter->Npeaks = atoi(argv[i]);
	  if(c[cn].MatchedFilter->Npeaks < 1) {
	    fprintf(stderr, "-matchedfilter: Npeaks must be >= 1 (got %d)\n", c[cn].MatchedFilter->Npeaks);
	    listcommands(argv[iterm], p);
	  }
	  i++;
	  if(i >= argc) listcommands(argv[iterm], p);
	  c[cn].MatchedFilter->omatchfile = atoi(argv[i]);
	  if(c[cn].MatchedFilter->omatchfile) {
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    sprintf(c[cn].MatchedFilter->outdir, "%s", argv[i]);
	  }
	  /* Trailing strict-order keywords: min_separation, whiten, maskpoints. */

	  /* "min_separation" sep */
	  i++;
	  if(i < argc && !strcmp(argv[i], "min_separation")) {
	    c[cn].MatchedFilter->min_sep_given = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    if(!strcmp(argv[i], "var")) {
	      c[cn].MatchedFilter->min_sep.source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i],
					      &(c[cn].MatchedFilter->min_sep.var),
					      VARTOOLS_VECTORTYPE_PERSTARDATA,
					      VARTOOLS_TYPE_DOUBLE);
	    } else if(!strcmp(argv[i], "expr")) {
	      c[cn].MatchedFilter->min_sep.source = VARTOOLS_SOURCE_EVALEXPRESSION;
	      i++;
	      if(i >= argc) listcommands(argv[iterm], p);
	      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MatchedFilter->min_sep.expr));
	    } else {
	      c[cn].MatchedFilter->min_sep.source = VARTOOLS_SOURCE_FIXED;
	      c[cn].MatchedFilter->min_sep.fixed = atof(argv[i]);
	    }
	  } else {
	    i--;
	  }

	  /* "whiten" */
	  i++;
	  if(i < argc && !strcmp(argv[i], "whiten")) {
	    c[cn].MatchedFilter->whiten = 1;
	  } else {
	    i--;
	  }

	  /* "maskpoints" maskvar */
	  i++;
	  if(i < argc && !strcmp(argv[i], "maskpoints")) {
	    c[cn].MatchedFilter->usemask = 1;
	    i++;
	    if(i >= argc) listcommands(argv[iterm], p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i],
					    &(c[cn].MatchedFilter->maskvar),
					    VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -aov_harm <\"var\" Nharmvar | \"expr\" Nharmexpr | Nharm> <\"var\" minpvar | \"expr\" minpexpr | minp> <\"var\" maxpvar | \"expr\" maxpexpr | maxp> <\"var\" subsamplevar | \"expr\" subsampleexpr | subsample> <\"var\" finetunevar | \"expr\" finetuneexpr | finetune> Npeaks operiodogram [outdir] [\"whiten\"] [\"clip\" clip clipiter] [\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\" | \"fix\" period | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum>>] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-aov_harm",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_HARMAOV;
	  if((c[cn].AovHarm = (_AovHarm *) malloc(sizeof(_AovHarm))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].AovHarm->Nharm_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->Nharm_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].AovHarm->Nharm_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AovHarm->Nharm_expr));
	  }
	  else {
	    c[cn].AovHarm->Nharm_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].AovHarm->Nharm = atoi(argv[i]);
	  }


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].AovHarm->minp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->minp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].AovHarm->minp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AovHarm->minp_expr));
	  }
	  else {
	    c[cn].AovHarm->minp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].AovHarm->minp = atof(argv[i]);
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].AovHarm->maxp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->maxp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].AovHarm->maxp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AovHarm->maxp_expr));
	  }
	  else {
	    c[cn].AovHarm->maxp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].AovHarm->maxp = atof(argv[i]);
	  }


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].AovHarm->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->subsample_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].AovHarm->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AovHarm->subsample_expr));
	  }
	  else {
	    c[cn].AovHarm->subsample_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].AovHarm->subsample = atof(argv[i]);
	  }


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].AovHarm->finetune_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->finetune_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].AovHarm->finetune_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].AovHarm->finetune_expr));
	  }
	  else {
	    c[cn].AovHarm->finetune_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].AovHarm->finetune = atof(argv[i]);
	  }

	  i++;
	  if(i < argc)
	    c[cn].AovHarm->Npeaks = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].AovHarm->operiodogram = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].AovHarm->operiodogram)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].AovHarm->outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  sprintf(c[cn].AovHarm->suffix,".aov_harm");
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"whiten",6) && strlen(argv[i]) == 6)
		{
		  c[cn].AovHarm->whiten = 1;
		}
	      else
		{
		  i--;
		  c[cn].AovHarm->whiten = 0;
		}
	    }
	  else
	    {
	      i--;
	      c[cn].AovHarm->whiten = 0;
	    }
	  c[cn].AovHarm->clip = 5.0;
	  c[cn].AovHarm->clipiter = 1;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"clip",4) && strlen(argv[i]) == 4)
		{
		  i++;
		  if(i < argc)
		    c[cn].AovHarm->clip = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].AovHarm->clipiter = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;

	  c[cn].AovHarm->fixperiodSNR = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"fixperiodSNR",12) && strlen(argv[i]) == 12)
		{
		  c[cn].AovHarm->fixperiodSNR = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_AOV;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOAOV);
			  else
			    c[cn].AovHarm->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_LS;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_LS)
				m = l;
			    }
			  if(m < 0 || m == cn)
			    vt_error(ERR_KILLHARM_NOLS);
			  else
			    c[cn].AovHarm->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"injectharm",10) && strlen(argv[i]) == 10)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_INJECTHARM;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_INJECTHARM)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOINJECTHARM);
			  else
			    c[cn].AovHarm->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    {
			      c[cn].AovHarm->fixperiodSNR_fixedperiod = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_FIXCOLUMN;
			  i++;
			  if(i < argc)
			    increaselinkedcols(p, &(c[cn].AovHarm->fixperiodSNR_linkedcolumn), argv[i], cn);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].AovHarm->fixperiodSNR_pertype = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].AovHarm->fixperiodSNR_periods)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "AOVHARM_FIXPERIODSNR_PERIOD");
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].AovHarm->reportharmonics = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"reportharmonics"))
		c[cn].AovHarm->reportharmonics = 1;
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].AovHarm->usemask = 0;
	  c[cn].AovHarm->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].AovHarm->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].AovHarm->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -autocorrelation start stop step match-tolerance outdir [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-autocorrelation",16) && strlen(argv[i]) == 16)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_AUTOCORR;
	  if((c[cn].Autocorr = (_Autocorr *) malloc(sizeof(_Autocorr))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Autocorr, start, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Autocorr, stop, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Autocorr, step, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    sprintf(c[cn].Autocorr->outdir,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  sprintf(c[cn].Autocorr->suffix,".autocorr");
	  c[cn].Autocorr->usemask = 0;
	  c[cn].Autocorr->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Autocorr->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Autocorr->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}
      
      /*-converttime
    <"input" <"mjd" | "jd" | "hjd" | "bjd" >>
    ["inputsubtract" value] ["inputsys-tdb" | "inputsys-utc"]
    <"output" <"mjd" | "jd" | "hjd" | "bjd" >>
    ["outputsubtract" value] ["outputsys-tdb" | "outputsys-utc"]
    ["radec" <"list" ["column" col] | "fix" raval decval | 
              "expr" raexpr decexpr | "perJD expr" raexpr decexpr |
              "perJD fromlc" ralccol declccol> ["epoch" epoch]]
    ["ppm" <"list" ["column" col] | "fix" mu_ra mu_dec>]
    ["input-radec" <"list" ["column" col] | "fix" raval decval |
                    "expr" raexpr decexpr" | "perJD expr" raexpr decexpr |
                    "perJD fromlc" ralccol declccol> ["epoch" epoch]]
    ["input-ppm" <"list" ["column" col] | "fix" mu_ra mu_dec>] 
    ["ephemfile" file] ["leapsecfile" file] ["planetdatafile" file]
    ["observatory" < code | "show-codes">
        | "coords"
            <"fix" latitude[deg] longitude[deg_W] altitude[m]
            | "list" ["column" collat collong colalt]
            | "fromlc" collat collong colalt>] */
      else if(!strncmp(argv[i],"-converttime",12) && strlen(argv[i]) == 12)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_CONVERTTIME;
	  if((c[cn].ConvertTime = (_ConvertTime *) malloc(sizeof(_ConvertTime))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(strncmp(argv[i],"input",5) || strlen(argv[i]) != 5)
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"mjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->inputtimetype = TIMETYPE_MJD;
		}
	      else if(!strncmp(argv[i],"jd",2) && strlen(argv[i]) == 2)
		{
		  c[cn].ConvertTime->inputtimetype = TIMETYPE_JD;
		}
	      else if(!strncmp(argv[i],"hjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->inputtimetype = TIMETYPE_HJD;
		}
	      else if(!strncmp(argv[i],"bjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->inputtimetype = TIMETYPE_BJD;
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].ConvertTime->inputsubtractval = 0.;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"inputsubtract",13) && strlen(argv[i]) == 13)
		{
		  i++;
		  if(i < argc)
		    {
		      c[cn].ConvertTime->inputsubtractval = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].ConvertTime->inputsys = TIMESYSTEM_UTC;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"inputsys-tdb",12) && strlen(argv[i]) == 12)
		c[cn].ConvertTime->inputsys = TIMESYSTEM_TDB;
	      else if(!strncmp(argv[i],"inputsys-utc",12) && strlen(argv[i]) == 12)
		c[cn].ConvertTime->inputsys = TIMESYSTEM_UTC;
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i >= argc || (strncmp(argv[i],"output",6) || strlen(argv[i]) != 6))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"mjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->outputtimetype = TIMETYPE_MJD;
		}
	      else if(!strncmp(argv[i],"jd",2) && strlen(argv[i]) == 2)
		{
		  c[cn].ConvertTime->outputtimetype = TIMETYPE_JD;
		}
	      else if(!strncmp(argv[i],"hjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->outputtimetype = TIMETYPE_HJD;
		}
	      else if(!strncmp(argv[i],"bjd",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->outputtimetype = TIMETYPE_BJD;
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].ConvertTime->outputsubtractval = 0.;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"outputsubtract",14) && strlen(argv[i]) == 14)
		{
		  i++;
		  if(i < argc)
		    {
		      c[cn].ConvertTime->outputsubtractval = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].ConvertTime->outputsys = c[cn].ConvertTime->inputsys;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"outputsys-tdb",13) && strlen(argv[i]) == 13)
		c[cn].ConvertTime->outputsys = TIMESYSTEM_TDB;
	      else if(!strncmp(argv[i],"outputsys-utc",13) && strlen(argv[i]) == 13)
		c[cn].ConvertTime->outputsys = TIMESYSTEM_UTC;
	      else
		i--;
	    }
	  else
	    i--;

	  c[cn].ConvertTime->useradec = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"radec",5) && strlen(argv[i]) == 5)
		{
		  c[cn].ConvertTime->useradec = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].ConvertTime->radec_source = VARTOOLS_SOURCE_INLIST;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			    else
			      i--;
			  }
			  else i--;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->ravals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_RA");
			  if(k > 0) k++;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->decvals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_DEC");
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].ConvertTime->radec_source = VARTOOLS_SOURCE_FIXED;
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->raval_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->decval_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].ConvertTime->radec_source = VARTOOLS_SOURCE_EVALEXPRESSION;
			  i++;
			  if(i >= argc)
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->raval_expr));
			  i++;
			  if(i >= argc)
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->decval_expr));
			}
		      else if(!strcmp(argv[i],"perJD")) {
			i++;
			if(i < argc) {
			  if(!strcmp(argv[i],"expr")) {
			    c[cn].ConvertTime->radec_source = VARTOOLS_SOURCE_EVALEXPRESSION_LC;
			    i++;
			    if(i >= argc)
			      listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->raval_lcexpr));
			    i++;
			    if(i >= argc)
			      listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->decval_lcexpr));
			  }
			  else if(!strncmp(argv[i],"fromlc",6) && strlen(argv[i]) == 6) {
			    c[cn].ConvertTime->radec_source = VARTOOLS_SOURCE_LC;
			    i++;
			    if(i < argc) {
			      c[cn].ConvertTime->raval_lc_col = atoi(argv[i]);
			      RegisterDataFromLightCurve(p, 
							 &(c[cn].ConvertTime->raval_lcvals), 
							 VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
							 0, 0, NULL, NULL,
							 c[cn].ConvertTime->raval_lc_col,
							 "RightAscension");
			    }
			    else
			      listcommands(argv[iterm],p);
			    i++;
			    if(i < argc) {
			      c[cn].ConvertTime->decval_lc_col = atoi(argv[i]);
			      RegisterDataFromLightCurve(p, 
							 &(c[cn].ConvertTime->decval_lcvals), 
							 VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
							 0, 0, NULL, NULL,
							 c[cn].ConvertTime->decval_lc_col,
							 "Declination");
			    }
			    else
			      listcommands(argv[iterm],p);
			  }
			}
			else
			  listcommands(argv[iterm],p);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  c[cn].ConvertTime->radecepoch = 2000.0;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"epoch",5) && strlen(argv[i]) == 5)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->radecepoch = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].ConvertTime->useppm = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"ppm",3) && strlen(argv[i]) == 3)
		{
		  c[cn].ConvertTime->useppm = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].ConvertTime->ppm_source = VARTOOLS_SOURCE_INLIST;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			    else
			      i--;
			  }
			  else i--;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->ppm_mu_ra_vals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_PPM_MU_RA");
			  if(k > 0) k++;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->ppm_mu_dec_vals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_PPM_MU_DEC");
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].ConvertTime->ppm_source = VARTOOLS_SOURCE_FIXED;
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->ppm_mu_ra_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			  i++;
			  if(i < argc)
			    c[cn].ConvertTime->ppm_mu_dec_fix = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;

	  c[cn].ConvertTime->useinput_radec = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"input-radec",11) && strlen(argv[i]) == 11)
		{
		  c[cn].ConvertTime->useinput_radec = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].ConvertTime->inputradec_source = VARTOOLS_SOURCE_INLIST;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			    else
			      i--;
			  }
			  else i--;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->inputravals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_INPUT_RA");
			  if(k > 0) k++;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->inputdecvals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_INPUT_DEC");

			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].ConvertTime->inputradec_source = VARTOOLS_SOURCE_FIXED;
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->inputraval_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->inputdecval_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].ConvertTime->inputradec_source = VARTOOLS_SOURCE_EVALEXPRESSION;
			  i++;
			  if(i >= argc)
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->inputraval_expr));
			  i++;
			  if(i >= argc)
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->inputdecval_expr));
			}
		      else if(!strcmp(argv[i],"perJD")) {
			i++;
			if(i < argc) {
			  if(!strcmp(argv[i],"expr")) {
			    c[cn].ConvertTime->inputradec_source = VARTOOLS_SOURCE_EVALEXPRESSION_LC;
			    i++;
			    if(i >= argc)
			      listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->inputraval_lcexpr));
			    i++;
			    if(i >= argc)
			      listcommands(argv[iterm],p);
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->inputdecval_lcexpr));
			  }
			  else if(!strncmp(argv[i],"fromlc",6) && strlen(argv[i]) == 6) {
			    c[cn].ConvertTime->inputradec_source = VARTOOLS_SOURCE_LC;
			    i++;
			    if(i < argc) {
			      c[cn].ConvertTime->inputraval_lc_col = atoi(argv[i]);
			      RegisterDataFromLightCurve(p, 
							 &(c[cn].ConvertTime->inputraval_lcvals), 
							 VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
							 0, 0, NULL, NULL,
							 c[cn].ConvertTime->inputraval_lc_col,
							 "RightAscension");
			    }
			    else
			      listcommands(argv[iterm],p);
			    i++;
			    if(i < argc) {
			      c[cn].ConvertTime->inputdecval_lc_col = atoi(argv[i]);
			      RegisterDataFromLightCurve(p, 
							 &(c[cn].ConvertTime->inputdecval_lcvals), 
							 VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
							 0, 0, NULL, NULL,
							 c[cn].ConvertTime->inputdecval_lc_col,
							 "Declination");
			    }
			    else
			      listcommands(argv[iterm],p);
			  }
			}
			else
			  listcommands(argv[iterm],p);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  c[cn].ConvertTime->inputradecepoch = 2000.0;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"epoch",5) && strlen(argv[i]) == 5)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->inputradecepoch = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].ConvertTime->useinputppm = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"input-ppm",9) && strlen(argv[i]) == 9)
		{
		  c[cn].ConvertTime->useinputppm = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].ConvertTime->inputppm_source = VARTOOLS_SOURCE_INLIST;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			    else
			      i--;
			  }
			  else i--;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->inputppm_mu_ra_vals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_INPUT_PPM_MU_RA");
			  if(k > 0) k++;
			  RegisterDataFromInputList(p, 
						    (void *)(&(c[cn].ConvertTime->inputppm_mu_dec_vals)), 
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "CONVERTTIME_INPUT_PPM_MU_DEC");
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].ConvertTime->inputppm_source = VARTOOLS_SOURCE_FIXED;
			  i++;
			  if(i < argc)
			    {
			      c[cn].ConvertTime->inputppm_mu_ra_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			  i++;
			  if(i < argc)
			    c[cn].ConvertTime->inputppm_mu_dec_fix = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
#ifdef _HAVE_CSPICE	  
	  c[cn].ConvertTime->ephemfile[0] = '\0';
	  c[cn].ConvertTime->leapsecfile[0] = '\0';
	  c[cn].ConvertTime->planetdatafile[0] = '\0';
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"ephemfile",9) && strlen(argv[i]) == 9) {
	      i++;
	      if(i < argc)
		sprintf(c[cn].ConvertTime->ephemfile,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"leapsecfile",11) && strlen(argv[i]) == 11) {
	      i++;
	      if(i < argc)
		sprintf(c[cn].ConvertTime->leapsecfile,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"planetdatafile",14) && strlen(argv[i]) == 14) {
	      i++;
	      if(i < argc)
		sprintf(c[cn].ConvertTime->planetdatafile,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_NONE;
	  c[cn].ConvertTime->obs_coords_usexyz = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"observatory",11) && strlen(argv[i]) == 11) {
	      c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_FIXED;
	      i++;
	      if(i < argc) {
		ParseObservatoryCode(argv[i],
				     &(c[cn].ConvertTime->obslat_fixval),
				     &(c[cn].ConvertTime->obslong_fixval),
				     &(c[cn].ConvertTime->obsalt_fixval));
	      } else
		listcommands(argv[iterm],p);
	    }
	    else if(!strncmp(argv[i],"coords",6) && strlen(argv[i]) == 6) {
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"xyz")) {
		  c[cn].ConvertTime->obs_coords_usexyz = 1;
		  i++;
		}
	      }
	      if(i < argc) {
		if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3) {
		  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_FIXED;
		  i++;
		  if(i < argc)
		    c[cn].ConvertTime->obslat_fixval = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].ConvertTime->obslong_fixval = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].ConvertTime->obsalt_fixval = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
		else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4) {
		  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_INLIST;
		  j = 0; k = 0; l = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			j = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		      i++;
		      if(i < argc)
			l = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) &(c[cn].ConvertTime->obslat_listvals),
					    VARTOOLS_TYPE_DOUBLE,
					    0, cn, 0, 0, NULL, j, 
					    "CONVERTTIME_OBSLAT");
		  RegisterDataFromInputList(p,
					    (void *) &(c[cn].ConvertTime->obslong_listvals),
					    VARTOOLS_TYPE_DOUBLE,
					    0, cn, 0, 0, NULL, k, 
					    "CONVERTTIME_OBSLONG");
		  RegisterDataFromInputList(p,
					    (void *) &(c[cn].ConvertTime->obsalt_listvals),
					    VARTOOLS_TYPE_DOUBLE,
					    0, cn, 0, 0, NULL, l, 
					    "CONVERTTIME_OBSALT");
		}
		else if(!strncmp(argv[i],"fromlc",6) && strlen(argv[i]) == 6) {
		  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_LC;
		  i++;
		  if(i < argc) {
		    c[cn].ConvertTime->obslat_lc_col = atoi(argv[i]);
		    RegisterDataFromLightCurve(p, 
					       &(c[cn].ConvertTime->obslat_lcvals), 
					       VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
					       0, 0, NULL, NULL,
					       c[cn].ConvertTime->obslat_lc_col,
					       "ObsLatitude");
		  }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    c[cn].ConvertTime->obslong_lc_col = atoi(argv[i]);
		    RegisterDataFromLightCurve(p, 
					       &(c[cn].ConvertTime->obslong_lcvals), 
					       VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
					       0, 0, NULL, NULL,
					       c[cn].ConvertTime->obslong_lc_col,
					       "ObsLongitude");
		  }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    c[cn].ConvertTime->obsalt_lc_col = atoi(argv[i]);
		    RegisterDataFromLightCurve(p, 
					       &(c[cn].ConvertTime->obsalt_lcvals), 
					       VARTOOLS_TYPE_DOUBLE, 0, 0, cn, 
					       0, 0, NULL, NULL,
					       c[cn].ConvertTime->obsalt_lc_col,
					       "ObsAltitude");
		  }
		  else
		    listcommands(argv[iterm],p);
		}
		else if(!strcmp(argv[i],"expr")) {
		  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_EVALEXPRESSION;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obslat_expr));
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obslong_expr));
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obsalt_expr));
		}
		else if(!strcmp(argv[i],"lcexpr")) {
		  c[cn].ConvertTime->source_obs_coords = VARTOOLS_SOURCE_EVALEXPRESSION_LC;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obslat_lcexpr));
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obslong_lcexpr));
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].ConvertTime->obsalt_lcexpr));
		}
		else
		  listcommands(argv[iterm],p);
	      }
	      else
		listcommands(argv[iterm],p);
	    }
	    else i--;
	  }
	  else i--;

	  load_cspice_kernels(c[cn].ConvertTime->ephemfile,
			      c[cn].ConvertTime->leapsecfile,
			      c[cn].ConvertTime->planetdatafile,
			      c[cn].ConvertTime->inputtimetype,
			      c[cn].ConvertTime->outputtimetype,
			      c[cn].ConvertTime->inputsys,
			      c[cn].ConvertTime->outputsys);
	  if(!c[cn].ConvertTime->useradec) {
	    if(c[cn].ConvertTime->inputtimetype == TIMETYPE_BJD ||
	       c[cn].ConvertTime->outputtimetype == TIMETYPE_BJD ||
	       c[cn].ConvertTime->inputtimetype == TIMETYPE_HJD ||
	       c[cn].ConvertTime->outputtimetype == TIMETYPE_HJD)
	      vt_error(ERR_CONVERTTIME_NORADEC);
	  }
	  
#endif
	  cn++;
	}


      /* -linfit function paramlist [\"modelvar\" varname] [\"correctlc\"] [\"omodel\" model_outdir] [\"fitmask\" maskvar]" */
      else if(!strcmp(argv[i],"-linfit"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_LINFIT;
	  if((c[cn].Linfit = (_Linfit *) malloc(sizeof(_Linfit))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(ParseLinfitCommand(&i, argc, argv, p, c[cn].Linfit, &c[cn]))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -nonlinfit function paramlist [\"priors\" var1=-2ln(P1),var2=-2ln(P2),...] [\"constraints\" constraint_expr1,constraint_expr2,...] <\"amoeba\" [\"tolerance\" tol] [\"maxsteps\" max] | \"mcmc\" [\"Naccept\" Naccept | \"Nlinkstotal\" Notal] [\"fracburnin\" frac_burnin] [\"eps\" eps] [\"skipamoeba\"] [\"chainstats\" expression_list  stats_list] [\"maxmemstore\" max_mem_store] [\"outchains\" outdir [\"printevery\" printevery]] > [\"modelvar\" varname] [\"correctlc\"] [\"omodel\" model_outdir]" */
      else if(!strcmp(argv[i],"-nonlinfit"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_NONLINFIT;
	  if((c[cn].Nonlinfit = (_Nonlinfit *) malloc(sizeof(_Nonlinfit))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(ParseNonlinfitCommand(&i, argc, argv, p, c[cn].Nonlinfit, &c[cn]))
	    listcommands(argv[iterm],p);
	  if(c[cn].Nonlinfit->use_covar) {
	    c[cn].require_sort = 1;
	    c[cn].require_distinct = 1;
	  }
	  cn++;
	}

      /* -if command1.... [-elif command...] [-else] [-fi] */
      else if(!strcmp(argv[i],"-if") ||
	      !strcmp(argv[i],"-elif") ||
	      !strcmp(argv[i],"-else") ||
	      !strcmp(argv[i],"-fi"))
	{
	  iterm = i;
	  increaseNcommands(p, &c);
	  c[cn].cnum = CNUM_IF;
	  if(ParseIfCommand(&i, argc, argv, cn, p, c))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -LS <\"var\" minpvar | \"expr\" minpexpr | minp> <\"var\" maxpvar | \"expr\" maxpexpr | maxp> <\"var\" subsamplevar | \"expr\" subsampleexpr | subsample> Npeaks operiodogram [outdir] [\"noGLS\"] [\"whiten\"] [\"clip\" clip clipiter] [\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\" | \"fix\" period | \"list\" ["column" col] | \"fixcolumn\" <colname | colnum>>] [\"bootstrap\" Nbootstrap] ["maskpoints" maskvar]*/
      else if(!strncmp(argv[i],"-LS",3) && strlen(argv[i]) == 3)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_LS;
	  if((c[cn].Ls = (_Ls *) malloc(sizeof(_Ls))) == NULL)
	    vt_error(ERR_MEMALLOC);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Ls->minp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ls->minp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Ls->minp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ls->minp_expr));
	  }
	  else {
	    c[cn].Ls->minp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ls->minp = atof(argv[i]);
	  }


	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Ls->maxp_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ls->maxp_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Ls->maxp_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ls->maxp_expr));
	  }
	  else {
	    c[cn].Ls->maxp_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ls->maxp = atof(argv[i]);
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Ls->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ls->subsample_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Ls->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Ls->subsample_expr));
	  }
	  else {
	    c[cn].Ls->subsample_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Ls->subsample = atof(argv[i]);
	  }

	  i++;
	  if(i < argc)
	    c[cn].Ls->Npeaks = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Ls->operiodogram = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Ls->operiodogram)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Ls->outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  sprintf(c[cn].Ls->suffix,".ls");
	  c[cn].Ls->use_orig_ls = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"noGLS"))
		{
		  c[cn].Ls->use_orig_ls = 1;
		}
	      else
		{
		  i--;
		}
	    }
	  else
	    {
	      i--;
	    }
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"whiten",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Ls->whiten = 1;
		}
	      else
		{
		  i--;
		  c[cn].Ls->whiten = 0;
		}
	    }
	  else
	    {
	      i--;
	      c[cn].Ls->whiten = 0;
	    }
	  c[cn].Ls->clip = 5.0;
	  c[cn].Ls->clipiter = 1;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"clip",4) && strlen(argv[i]) == 4)
		{
		  i++;
		  if(i < argc)
		    c[cn].Ls->clip = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Ls->clipiter = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].Ls->fixperiodSNR = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"fixperiodSNR",12) && strlen(argv[i]) == 12)
		{
		  c[cn].Ls->fixperiodSNR = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_AOV;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOAOV);
			  else
			    c[cn].Ls->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_LS;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_LS)
				m = l;
			    }
			  if(m < 0 || m == cn)
			    vt_error(ERR_KILLHARM_NOLS);
			  else
			    c[cn].Ls->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"injectharm",10) && strlen(argv[i]) == 10)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_INJECTHARM;
			  m = -1;
			  /* Get the index for the last aov command */
			  for(l = 0; l < cn; l++)
			    {
			      if(c[l].cnum == CNUM_INJECTHARM)
				m = l;
			    }
			  if(m < 0)
			    vt_error(ERR_KILLHARM_NOINJECTHARM);
			  else
			    c[cn].Ls->fixperiodSNR_lastaovindex = m;
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    {
			      c[cn].Ls->fixperiodSNR_fixedperiod = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_FIXCOLUMN;
			  i++;
			  if(i < argc)
			    increaselinkedcols(p, &(c[cn].Ls->fixperiodSNR_linkedcolumn), argv[i], cn);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Ls->fixperiodSNR_pertype = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].Ls->fixperiodSNR_periods)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "LS_FIXPERIODSNR_PERIOD");
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].Ls->dobootstrapfap = 0;
	  c[cn].Ls->Nbootstrap = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"bootstrap"))
		{
		  c[cn].Ls->dobootstrapfap = 1;
		  i++;
		  if(i < argc)
		    c[cn].Ls->Nbootstrap = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		{
		  i--;
		}
	    }
	  else
	    {
	      i--;
	    }
	  c[cn].Ls->usemask = 0;
	  c[cn].Ls->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Ls->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Ls->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -GetLSAmpThresh <\"ls\" | \"list\" [\"column\" col]> minp thresh <\"harm\" Nharm Nsubharm | \"file\" listfile> [\"noGLS\"] */
      else if(!strncmp(argv[i],"-GetLSAmpThresh",15) && strlen(argv[i]) == 15)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_GETLSAMPTHRESH;
	  if((c[cn].GetLSAmpThresh = (_GetLSAmpThresh *) malloc(sizeof(_GetLSAmpThresh))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].GetLSAmpThresh->line_size = MAXLEN;
	  c[cn].GetLSAmpThresh->line = malloc(c[cn].GetLSAmpThresh->line_size);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].GetLSAmpThresh->pertype = PERTYPE_LS;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].GetLSAmpThresh->lastlsindex = m;
		}
	      else
		{
		  c[cn].GetLSAmpThresh->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].GetLSAmpThresh->period)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "GETLSAMPTHRESH_PERIOD");
		}
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].GetLSAmpThresh->minPer = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].GetLSAmpThresh->thresh = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"harm",4) && strlen(argv[i]) == 4)
		{
		  c[cn].GetLSAmpThresh->harm_specsigflag = 0;
		  i++;
		  if(i < argc)
		    c[cn].GetLSAmpThresh->Nharm = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].GetLSAmpThresh->Nsubharm = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"file",4) && strlen(argv[i]) == 4)
		{
		  c[cn].GetLSAmpThresh->harm_specsigflag = 1;
		  i++;
		  if(i < argc)
		    sprintf(c[cn].GetLSAmpThresh->listfilename,"%s",argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  if((c[cn].GetLSAmpThresh->listfile = fopen(c[cn].GetLSAmpThresh->listfilename,"r")) == NULL)
		    {
		      vt_error2(ERR_FILENOTFOUND,c[cn].GetLSAmpThresh->listfilename);
		    }
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].GetLSAmpThresh->use_orig_ls = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"noGLS")) {
	      c[cn].GetLSAmpThresh->use_orig_ls = 1;
	    } else {
	      i--;
	    }
	  } else
	    i--;
	  cn++;
	}
      
      /* -o outdir : Ouput light curves */
      else if(!strncmp(argv[i],"-o",2) && strlen(argv[i]) == 2)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_OUTPUTLCS;
	  if((c[cn].Outputlcs = (_Outputlcs *) malloc(sizeof(_Outputlcs))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    sprintf(c[cn].Outputlcs->outdir,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Outputlcs->useformat = 0;
	  c[cn].Outputlcs->usecolumnformat = 0;
	  c[cn].Outputlcs->sepchar = ' ';
	  c[cn].Outputlcs->variables = NULL;
	  c[cn].Outputlcs->Nvar = 0;
	  c[cn].Outputlcs->printfformats = NULL;
	  c[cn].Outputlcs->varnames = NULL;
	  c[cn].Outputlcs->outfits = 0;
	  c[cn].Outputlcs->outgzip = 0;
	  c[cn].Outputlcs->outbzip2 = 0;
	  c[cn].Outputlcs->copyheaderfrominput = 0;
	  c[cn].Outputlcs->logcommandline = 0;
	  c[cn].Outputlcs->noclobber = 0;
	  c[cn].Outputlcs->useoutnamecommand = 0;
	  c[cn].Outputlcs->outnamecommand = NULL;
	  c[cn].Outputlcs->descriptions = NULL;
	  c[cn].Outputlcs->units = NULL;  /* so FreeCommands can free on non-NULL */
	  c[cn].Outputlcs->namefrominlist = 0;
	  c[cn].Outputlcs->inputlistoutnames = NULL;
	  c[cn].Outputlcs->usechangesuffix = 0;
	  c[cn].Outputlcs->changesuffix_remove[0] = '\0';
	  c[cn].Outputlcs->changesuffix_add[0] = '\0';
	  c[cn].Outputlcs->allcols = 0;
	  c[cn].Outputlcs->allcols_nvars_snapshot = 0; /* filled in later by
	    CompileAllExpressions once we can observe which variables are
	    defined at the point where this -o command runs in the sequence. */
	  c[cn].Outputlcs->force_outdir_mode = 0;
	  c[cn].Outputlcs->capture_to_buffer = 0;
	  c[cn].Outputlcs->capture_skip_file = 0;
	  c[cn].Outputlcs->capture_id[0]     = '\0';
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"nameformat"))
		{
		  c[cn].Outputlcs->useformat = 1;
		  i++;
		  if(i < argc)
		    sprintf(c[cn].Outputlcs->format,"%s",argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"namecommand"))
		{
		  c[cn].Outputlcs->useoutnamecommand = 1;
		  i++;
		  if(i < argc) {
		    c[cn].Outputlcs->outnamecommand = (char *) malloc((strlen(argv[i])+1)*sizeof(char));
		    sprintf(c[cn].Outputlcs->outnamecommand,"%s",argv[i]);
		  }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"namefromlist"))
		{
		  c[cn].Outputlcs->namefrominlist = 1;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strcmp(argv[i],"column")) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Outputlcs->inputlistoutnames)),
					    VARTOOLS_TYPE_STRING,
					    0, cn, 0, 0, NULL, k,
					    "OUTPUTLCS_OUTFILENAME");
		}
	      else if(!strcmp(argv[i],"changesuffix"))
		{
		  c[cn].Outputlcs->usechangesuffix = 1;
		  i++;
		  if(i < argc)
		    sprintf(c[cn].Outputlcs->changesuffix_remove,"%s",argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    sprintf(c[cn].Outputlcs->changesuffix_add,"%s",argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"columnformat"))
		{
		  c[cn].Outputlcs->usecolumnformat = 1;
		  i++;
		  if(i < argc) {
		    sprintf(c[cn].Outputlcs->columnformat,"%s",argv[i]);
		    ParseOutputColumnFormat(c[cn].Outputlcs);
		  }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"allcols"))
		{
		  /* Defer column-list construction until CompileAllExpressions,
		     once every variable has been registered. */
		  c[cn].Outputlcs->allcols = 1;
		  c[cn].Outputlcs->usecolumnformat = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"delimiter"))
		{
		  i++;
		  if(i < argc) {
		    c[cn].Outputlcs->sepchar =  argv[i][0];
		  }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
#ifdef USECFITSIO
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"fits"))
		{
		  c[cn].Outputlcs->outfits = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"copyheader"))
		{
		  c[cn].Outputlcs->copyheaderfrominput = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
#endif
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"logcommandline"))
		{
		  c[cn].Outputlcs->logcommandline = 1;
		  p->storecmd = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"noclobber"))
		{
		  c[cn].Outputlcs->noclobber = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"gzip"))
		{
		  c[cn].Outputlcs->outgzip = 1;
		  c[cn].Outputlcs->outbzip2 = 0;
		}
	      else if(!strcmp(argv[i],"bzip2"))
		{
		  c[cn].Outputlcs->outbzip2 = 1;
		  c[cn].Outputlcs->outgzip = 0;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"forceoutdirmode"))
		{
		  c[cn].Outputlcs->force_outdir_mode = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"capture"))
		{
		  /* "-o <id> capture": the first -o arg (parsed into
		     ->outdir above) is actually the in-memory slot key, not
		     a filesystem path; copy it into ->capture_id and skip
		     the file write. */
		  c[cn].Outputlcs->capture_to_buffer = 1;
		  c[cn].Outputlcs->capture_skip_file = 1;
		  strncpy(c[cn].Outputlcs->capture_id,
			  c[cn].Outputlcs->outdir, MAXLEN - 1);
		  c[cn].Outputlcs->capture_id[MAXLEN - 1] = '\0';
		}
	      else if(!strcmp(argv[i],"capture_id"))
		{
		  /* "-o <path> [...] capture_id <id>": write the file as
		     normal AND snapshot the post-write LC state into the
		     in-memory slot keyed by <id>. */
		  c[cn].Outputlcs->capture_to_buffer = 1;
		  c[cn].Outputlcs->capture_skip_file = 0;
		  i++;
		  if(i < argc) {
		    strncpy(c[cn].Outputlcs->capture_id, argv[i], MAXLEN - 1);
		    c[cn].Outputlcs->capture_id[MAXLEN - 1] = '\0';
		  }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  cn++;
	}

      /* -Injectharm <\"list\" [\"column\" col] | \"fix\" per | \"rand\" minp maxp | \"logrand\" minp maxp | \"randfreq\" minf maxf | \"lograndfreq\" minf maxf> Nharm (<\"amplist\" [\"column\" col] | \"ampfix\" amp | \"amprand\" minamp maxamp | \"amplogrand\" minamp maxamp> [\"amprel\"] <\"phaselist\" [\"column\" col] | \"phasefix\" phase | \"phaserand\"> [\"phaserel\"])0...Nharm Nsubharm (<\"amplist\" [\"column\" col] | \"ampfix\" amp | \"amprand\" minamp maxamp | \"amplogrand\" minamp maxamp> [\"amprel\"] <\"phaselist\" [\"column\" col] | \"phasefix\" phase | \"phaserand\"> [\"phaserel\"])1...Nsubharm omodel [modeloutdir] */
      else if(!strncmp(argv[i],"-Injectharm",11) && strlen(argv[i]) == 11)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_INJECTHARM;
	  if((c[cn].Injectharm = (_Injectharm *) malloc(sizeof(_Injectharm))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Injectharm->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Injectharm->periods)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "INJECTHARM_PERIOD");
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Injectharm->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->fixperiod = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"var"))
		{
		  c[cn].Injectharm->pertype = PERTYPE_VAR;
		  i++;
		  if(i < argc)
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injectharm->fixperiod_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"expr"))
		{
		  c[cn].Injectharm->pertype = PERTYPE_EXPR;
		  i++;
		  if(i < argc)
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injectharm->fixperiod_expr));
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"rand",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Injectharm->pertype = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, minp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, maxp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"logrand",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injectharm->pertype = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, minp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, maxp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"randfreq",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injectharm->pertype = PERTYPE_UNIFORMRANDFREQ;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, minf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, maxf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"lograndfreq",11) && strlen(argv[i]) == 11)
		{
		  c[cn].Injectharm->pertype = PERTYPE_LOGRANDFREQ;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, minf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injectharm, maxf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Injectharm->Nharm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if((c[cn].Injectharm->harm_amptype = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_amprel = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_ampfix = (double *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double))) == NULL ||
	     (c[cn].Injectharm->harm_ampfix_source = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_ampfix_var = (_Variable **) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(_Variable *))) == NULL ||
	     (c[cn].Injectharm->harm_ampfix_expr = (_Expression **) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(_Expression *))) == NULL ||
	     (c[cn].Injectharm->harm_ampspec = (double ***) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double **))) == NULL ||
	     (c[cn].Injectharm->harm_minamp = (double *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double))) == NULL ||
	     (c[cn].Injectharm->harm_maxamp = (double *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double))) == NULL ||
	     (c[cn].Injectharm->harm_phasetype = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_phaserel = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_phasefix = (double *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double))) == NULL ||
	     (c[cn].Injectharm->harm_phasefix_source = (int *) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(int))) == NULL ||
	     (c[cn].Injectharm->harm_phasefix_var = (_Variable **) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(_Variable *))) == NULL ||
	     (c[cn].Injectharm->harm_phasefix_expr = (_Expression **) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(_Expression *))) == NULL ||
	     (c[cn].Injectharm->harm_phasespec = (double ***) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double **))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  for(l=0; l <= c[cn].Injectharm->Nharm; l++) {
	    c[cn].Injectharm->harm_ampfix_source[l] = VARTOOLS_SOURCE_FIXED;
	    c[cn].Injectharm->harm_ampfix_var[l] = NULL;
	    c[cn].Injectharm->harm_ampfix_expr[l] = NULL;
	    c[cn].Injectharm->harm_phasefix_source[l] = VARTOOLS_SOURCE_FIXED;
	    c[cn].Injectharm->harm_phasefix_var[l] = NULL;
	    c[cn].Injectharm->harm_phasefix_expr[l] = NULL;
	  }
	  for(l=0; l <= c[cn].Injectharm->Nharm; l++)
	    {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strncmp(argv[i],"amplist",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Injectharm->harm_ampspec[l])),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "INJECTHARM_HARM_AMP");
		}
	      else if(!strncmp(argv[i],"ampfix",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_ampfix[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"ampvar"))
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->harm_ampfix_source[l] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injectharm->harm_ampfix_var[l]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		}
	      else if(!strcmp(argv[i],"ampexpr"))
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->harm_ampfix_source[l] = VARTOOLS_SOURCE_EVALEXPRESSION;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injectharm->harm_ampfix_expr[l]));
		}
	      else if(!strncmp(argv[i],"amprand",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_minamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_maxamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"amplogrand",10) && strlen(argv[i]) == 10)
		{
		  c[cn].Injectharm->harm_amptype[l] = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_minamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_maxamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);

	      c[cn].Injectharm->harm_amprel[l] = 0;
	      i++;
	      if(i < argc)
		{
		  if(!strncmp(argv[i],"amprel",6) && strlen(argv[i]) == 6)
		    {
		      if(l)
			c[cn].Injectharm->harm_amprel[l] = 1;
		    }
		  else
		    i--;
		}
	      else
		i--;

	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strncmp(argv[i],"phaselist",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injectharm->harm_phasetype[l] = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Injectharm->harm_phasespec[l])),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "INJECTHARM_HARM_PHASE");
		}
	      else if(!strncmp(argv[i],"phasefix",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injectharm->harm_phasetype[l] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->harm_phasefix[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"phasevar"))
		{
		  c[cn].Injectharm->harm_phasetype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->harm_phasefix_source[l] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injectharm->harm_phasefix_var[l]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		}
	      else if(!strcmp(argv[i],"phaseexpr"))
		{
		  c[cn].Injectharm->harm_phasetype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->harm_phasefix_source[l] = VARTOOLS_SOURCE_EVALEXPRESSION;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injectharm->harm_phasefix_expr[l]));
		}
	      else if(!strncmp(argv[i],"phaserand",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injectharm->harm_phasetype[l] = PERTYPE_UNIFORMRAND;
		}
	      else
		listcommands(argv[iterm],p);

	      c[cn].Injectharm->harm_phaserel[l] = 0;
	      i++;
	      if(i < argc)
		{
		  if(!strncmp(argv[i],"phaserel",8) && strlen(argv[i]) == 8)
		    {
		      if(l)
			c[cn].Injectharm->harm_phaserel[l] = 1;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  i++;
	  if(i < argc)
	    c[cn].Injectharm->Nsubharm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Injectharm->Nsubharm > 0)
	    {
	      if((c[cn].Injectharm->subharm_amptype = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_amprel = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_ampfix = (double *) malloc((c[cn].Injectharm->Nsubharm))) == NULL ||
		 (c[cn].Injectharm->subharm_ampspec = (double ***) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double **))) == NULL ||
		 (c[cn].Injectharm->subharm_minamp = (double *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(double))) == NULL ||
		 (c[cn].Injectharm->subharm_maxamp = (double *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(double))) == NULL ||
		 (c[cn].Injectharm->subharm_phasetype = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_phaserel = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_phasefix = (double *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(double))) == NULL ||
		 (c[cn].Injectharm->subharm_ampfix_source = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_ampfix_var = (_Variable **) malloc((c[cn].Injectharm->Nsubharm) * sizeof(_Variable *))) == NULL ||
		 (c[cn].Injectharm->subharm_ampfix_expr = (_Expression **) malloc((c[cn].Injectharm->Nsubharm) * sizeof(_Expression *))) == NULL ||
		 (c[cn].Injectharm->subharm_phasefix_source = (int *) malloc((c[cn].Injectharm->Nsubharm) * sizeof(int))) == NULL ||
		 (c[cn].Injectharm->subharm_phasefix_var = (_Variable **) malloc((c[cn].Injectharm->Nsubharm) * sizeof(_Variable *))) == NULL ||
		 (c[cn].Injectharm->subharm_phasefix_expr = (_Expression **) malloc((c[cn].Injectharm->Nsubharm) * sizeof(_Expression *))) == NULL ||
		 (c[cn].Injectharm->subharm_phasespec = (double ***) malloc((c[cn].Injectharm->Nharm + 1) * sizeof(double **))) == NULL)
		vt_error(ERR_MEMALLOC);
	      for(l=0; l < c[cn].Injectharm->Nsubharm; l++) {
		c[cn].Injectharm->subharm_ampfix_source[l] = VARTOOLS_SOURCE_FIXED;
		c[cn].Injectharm->subharm_ampfix_var[l] = NULL;
		c[cn].Injectharm->subharm_ampfix_expr[l] = NULL;
		c[cn].Injectharm->subharm_phasefix_source[l] = VARTOOLS_SOURCE_FIXED;
		c[cn].Injectharm->subharm_phasefix_var[l] = NULL;
		c[cn].Injectharm->subharm_phasefix_expr[l] = NULL;
	      }
	    }
	  for(l=0; l < c[cn].Injectharm->Nsubharm; l++)
	    {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strncmp(argv[i],"amplist",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Injectharm->subharm_ampspec[l])),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "INJECTHARM_SUBHARM_AMP");
		}
	      else if(!strncmp(argv[i],"ampfix",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_ampfix[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"ampvar"))
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->subharm_ampfix_source[l] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injectharm->subharm_ampfix_var[l]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		}
	      else if(!strcmp(argv[i],"ampexpr"))
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->subharm_ampfix_source[l] = VARTOOLS_SOURCE_EVALEXPRESSION;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injectharm->subharm_ampfix_expr[l]));
		}
	      else if(!strncmp(argv[i],"amprand",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_minamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_maxamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"amplogrand",10) && strlen(argv[i]) == 10)
		{
		  c[cn].Injectharm->subharm_amptype[l] = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_minamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_maxamp[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);

	      c[cn].Injectharm->subharm_amprel[l] = 0;
	      i++;
	      if(i < argc)
		{
		  if(!strncmp(argv[i],"amprel",6) && strlen(argv[i]) == 6)
		    c[cn].Injectharm->subharm_amprel[l] = 1;
		  else
		    i--;
		}
	      else
		i--;

	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strncmp(argv[i],"phaselist",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injectharm->subharm_phasetype[l] = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc) {
			k = atoi(argv[i]);
		      }
		      else
			listcommands(argv[iterm],p);
		    }
		    else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *)(&(c[cn].Injectharm->subharm_phasespec[l])),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "INJECTHARM_SUBHARM_PHASE");
		}
	      else if(!strncmp(argv[i],"phasefix",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injectharm->subharm_phasetype[l] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injectharm->subharm_phasefix[l] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"phasevar"))
		{
		  c[cn].Injectharm->subharm_phasetype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->subharm_phasefix_source[l] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injectharm->subharm_phasefix_var[l]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		}
	      else if(!strcmp(argv[i],"phaseexpr"))
		{
		  c[cn].Injectharm->subharm_phasetype[l] = PERTYPE_FIX;
		  c[cn].Injectharm->subharm_phasefix_source[l] = VARTOOLS_SOURCE_EVALEXPRESSION;
		  i++;
		  if(i >= argc) listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injectharm->subharm_phasefix_expr[l]));
		}
	      else if(!strncmp(argv[i],"phaserand",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injectharm->subharm_phasetype[l] = PERTYPE_UNIFORMRAND;
		}
	      else
		listcommands(argv[iterm],p);

	      c[cn].Injectharm->subharm_phaserel[l] = 0;
	      i++;
	      if(i < argc)
		{
		  if(!strncmp(argv[i],"phaserel",8) && strlen(argv[i]) == 8)
		    c[cn].Injectharm->subharm_phaserel[l] = 1;
		  else
		    i--;
		}
	      else
		i--;
	    }
	  i++;
	  if(i < argc)
	    c[cn].Injectharm->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Injectharm->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Injectharm->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Injectharm->modelsuffix,".injectharm.model");
	    }
	  cn++;
	}

      /* -Injecttransit <\"Plist\" [\"column\" col] | \"Pfix\" per | \"Prand\" minp maxp | \"Plogrand\" minp maxp | \"randfreq\" minf maxf | \"lograndfreq\" minf maxf> <\"Rplist\" [\"column\" col] | \"Rpfix\" Rp | \"Rprand\" minRp maxRp | \"Rplogrand\" minRp maxRp> <\"Mplist\" [\"column\" col] | \"Mpfix\" Mp | \"Mprand\" minMp maxMp | \"Mplogrand\" minMp maxMp> <\"phaselist\" [\"column\" col] | \"phasefix\" phase | \"phaserand> <\"sinilist\" [\"column\" col] | \"sinifix\" sin_i | \"sinirand\"> <\"eomega <\"elist\" [\"column\" col] | \"efix\" e | \"erand\"> <\"olist\" [\"column\" col] | \"ofix\" omega | \"orand\"> | \"hk\" <\"hlist\" [\"column\" col] | \"hfix\" h | \"hrand\"> <\"klist\" [\"column\" col] | \"kfix\" k | \"krand\">> <\"Mstarlist\" [\"column\" col] | \"Mstarfix\" Mstar> <\"Rstarlist\" [\"column\" col] | \"Rstarfix\" Rstar> <\"quad\" | \"nonlin\"> <\"ldlist\" [\"column\" col] | \"ldfix\" ld1 ... ldn> [\"dilute\" <\"list\" [\"column\" col] | \"fix\" dilute>] omodel [modeloutdir] */
      else if(!strncmp(argv[i],"-Injecttransit",14) && strlen(argv[i]) == 14)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_INJECTTRANSIT;
	  if((c[cn].Injecttransit = (_Injecttransit *) malloc(sizeof(_Injecttransit))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Plist",5) && strlen(argv[i]) == 5) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_PERIOD])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_PERIOD");
	      }
	      else if(!strncmp(argv[i],"Pfix",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_PERIOD] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Prand",5) && strlen(argv[i]) == 5)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Plogrand",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"Pexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_PERIOD]));
		}
	      else if(!strcmp(argv[i],"Pvar"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_VAR;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_PERIOD]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		}
	      else if(!strncmp(argv[i],"randfreq",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_UNIFORMRANDFREQ;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"lograndfreq",11) && strlen(argv[i]) == 11)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PERIOD] = PERTYPE_LOGRANDFREQ;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxf, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Rplist",6) && strlen(argv[i]) == 6) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_RP])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_RADIUS_PLANET");
	      }
	      else if(!strncmp(argv[i],"Rpfix",5) && strlen(argv[i]) == 5)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_RP] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Rprand",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minRp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxRp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Rplogrand",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minRp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxRp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"Rpexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_RP]));
		}
	      else if(!strcmp(argv[i],"Rpvar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_RP] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_RP]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Mplist",6) && strlen(argv[i]) == 6) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_MP])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_MASS_PLANET");
	      }
	      else if(!strncmp(argv[i],"Mpfix",5) && strlen(argv[i]) == 5)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_MP] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Mprand",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_UNIFORMRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minMp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxMp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"Mplogrand",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_LOGRAND;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, minMp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Injecttransit, maxMp, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"Mpexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_MP]));
		}
	      else if(!strcmp(argv[i],"Mpvar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_MP] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_MP]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"phaselist",9) && strlen(argv[i]) == 9) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_PHASE] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_PHASE])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_PHASE");
	      }
	      else if(!strncmp(argv[i],"phasefix",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PHASE] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_PHASE] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"phaserand",9) && strlen(argv[i]) == 9)
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_PHASE] = PERTYPE_UNIFORMRAND;
	      else if(!strcmp(argv[i],"phaseexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_PHASE] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_PHASE]));
		}
	      else if(!strcmp(argv[i],"phasevar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_PHASE] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_PHASE]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"sinilist",8) && strlen(argv[i]) == 8) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_SINI] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_SINI])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_SINI");
	      }
	      else if(!strncmp(argv[i],"sinifix",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_SINI] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_SINI] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"sinirand",8) && strlen(argv[i]) == 8)
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_SINI] = PERTYPE_UNIFORMRAND;
	      else if(!strcmp(argv[i],"siniexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_SINI] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_SINI]));
		}
	      else if(!strcmp(argv[i],"sinivar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_SINI] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_SINI]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"eomega",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injecttransit->eomegatype = 0;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"elist",5) && strlen(argv[i]) == 5) {
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_E] = PERTYPE_SPECIFIED;
			k = 0;
			i++;
			if(i < argc) {
			  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			    {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			} else i--;
			RegisterDataFromInputList(p,
						  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_E])),
						  VARTOOLS_TYPE_DOUBLE,
						  1, cn, 0, 0, NULL, k,
						  "INJECTTRANSIT_ECCEN");
		      }
		      else if(!strncmp(argv[i],"efix",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_E] = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    c[cn].Injecttransit->paramfix[INJECTTR_IDX_E] = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"erand",5) && strlen(argv[i]) == 5)
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_E] = PERTYPE_UNIFORMRAND;
		      else if(!strcmp(argv[i],"eexpr"))
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_E] = PERTYPE_EXPR;
			  i++;
			  if(i >= argc) 
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_E]));
			}
		      else if(!strcmp(argv[i],"evar"))
		        {
		          c[cn].Injecttransit->paramtype[INJECTTR_IDX_E] = PERTYPE_VAR;
		          i++;
		          if(i >= argc)
		            listcommands(argv[iterm],p);
		          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_E]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		        }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"olist",5) && strlen(argv[i]) == 5) {
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_OMEGA] = PERTYPE_SPECIFIED;
			k = 0;
			i++;
			if(i < argc) {
			  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			    {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			} else i--;
			RegisterDataFromInputList(p,
						  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_OMEGA])),
						  VARTOOLS_TYPE_DOUBLE,
						  1, cn, 0, 0, NULL, k,
						  "INJECTTRANSIT_OMEGA");
		      }
		      else if(!strncmp(argv[i],"ofix",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_OMEGA] = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    c[cn].Injecttransit->paramfix[INJECTTR_IDX_OMEGA] = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"orand",9) && strlen(argv[i]) == 5)
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_OMEGA] = PERTYPE_UNIFORMRAND;
		      else if(!strcmp(argv[i],"oexpr"))
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_OMEGA] = PERTYPE_EXPR;
			  i++;
			  if(i >= argc) 
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_OMEGA]));
			}
		      else if(!strcmp(argv[i],"ovar"))
		        {
		          c[cn].Injecttransit->paramtype[INJECTTR_IDX_OMEGA] = PERTYPE_VAR;
		          i++;
		          if(i >= argc)
		            listcommands(argv[iterm],p);
		          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_OMEGA]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		        }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  
		}
	      else if(!strncmp(argv[i],"hk",2) && strlen(argv[i]) == 2)
		{
		  c[cn].Injecttransit->eomegatype = 1;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"hlist",5) && strlen(argv[i]) == 5) {
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_H] = PERTYPE_SPECIFIED;
			k = 0;
			i++;
			if(i < argc) {
			  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			    {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			} else i--;
			RegisterDataFromInputList(p,
						  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_H])),
						  VARTOOLS_TYPE_DOUBLE,
						  1, cn, 0, 0, NULL, k,
						  "INJECTTRANSIT_H");
		      }
		      else if(!strncmp(argv[i],"hfix",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_H] = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    c[cn].Injecttransit->paramfix[INJECTTR_IDX_H] = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"hrand",5) && strlen(argv[i]) == 5)
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_H] = PERTYPE_UNIFORMRAND;
		      else if(!strcmp(argv[i],"hexpr"))
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_H] = PERTYPE_EXPR;
			  i++;
			  if(i >= argc) 
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_H]));
			}
		      else if(!strcmp(argv[i],"hvar"))
		        {
		          c[cn].Injecttransit->paramtype[INJECTTR_IDX_H] = PERTYPE_VAR;
		          i++;
		          if(i >= argc)
		            listcommands(argv[iterm],p);
		          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_H]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		        }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"klist",5) && strlen(argv[i]) == 5) {
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_K] = PERTYPE_SPECIFIED;
			k = 0;
			i++;
			if(i < argc) {
			  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			    {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			} else i--;
			RegisterDataFromInputList(p,
						  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_K])),
						  VARTOOLS_TYPE_DOUBLE,
						  1, cn, 0, 0, NULL, k,
						  "INJECTTRANSIT_K");
		      }
		      else if(!strncmp(argv[i],"kfix",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_K] = PERTYPE_FIX;
			  i++;
			  if(i < argc)
			    c[cn].Injecttransit->paramfix[INJECTTR_IDX_K] = atof(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"krand",5) && strlen(argv[i]) == 5)
			c[cn].Injecttransit->paramtype[INJECTTR_IDX_K] = PERTYPE_UNIFORMRAND;
		      else if(!strcmp(argv[i],"kexpr"))
			{
			  c[cn].Injecttransit->paramtype[INJECTTR_IDX_K] = PERTYPE_EXPR;
			  i++;
			  if(i >= argc) 
			    listcommands(argv[iterm],p);
			  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_K]));
			}
		      else if(!strcmp(argv[i],"kvar"))
		        {
		          c[cn].Injecttransit->paramtype[INJECTTR_IDX_K] = PERTYPE_VAR;
		          i++;
		          if(i >= argc)
		            listcommands(argv[iterm],p);
		          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_K]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		        }
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Mstarlist",9) && strlen(argv[i]) == 9) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_MSTAR] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_MSTAR])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_MASS_STAR");
	      }
	      else if(!strncmp(argv[i],"Mstarfix",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MSTAR] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_MSTAR] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"Mstarexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_MSTAR] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_MSTAR]));
		}
	      else if(!strcmp(argv[i],"Mstarvar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_MSTAR] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_MSTAR]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"Rstarlist",9) && strlen(argv[i]) == 9) {
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_RSTAR] = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		    {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_RSTAR])),
					  VARTOOLS_TYPE_DOUBLE,
					  1, cn, 0, 0, NULL, k,
					  "INJECTTRANSIT_RADIUS_STAR");
	      }
	      else if(!strncmp(argv[i],"Rstarfix",8) && strlen(argv[i]) == 8)
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RSTAR] = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Injecttransit->paramfix[INJECTTR_IDX_RSTAR] = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"Rstarexpr"))
		{
		  c[cn].Injecttransit->paramtype[INJECTTR_IDX_RSTAR] = PERTYPE_EXPR;
		  i++;
		  if(i >= argc) 
		    listcommands(argv[iterm],p);
		  parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_RSTAR]));
		}
	      else if(!strcmp(argv[i],"Rstarvar"))
	        {
	          c[cn].Injecttransit->paramtype[INJECTTR_IDX_RSTAR] = PERTYPE_VAR;
	          i++;
	          if(i >= argc)
	            listcommands(argv[iterm],p);
	          parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_RSTAR]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	        }
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"quad",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Injecttransit->ldtype = 0;
		  c[cn].Injecttransit->Nld = 2;
		}
	      else if(!strncmp(argv[i],"nonlin",6) && strlen(argv[i]) == 6)
		{
		  c[cn].Injecttransit->ldtype = 1;
		  c[cn].Injecttransit->Nld = 4;
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"ldlist",6) && strlen(argv[i]) == 6)
		{
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
		      {
			i++;
			if(i < argc)
			  k = atoi(argv[i]);
			else
			  listcommands(argv[iterm],p);
		      } else i--;
		  } else i--;
		  for(j=0;j<c[cn].Injecttransit->Nld;j++) {
		    c[cn].Injecttransit->paramtype[INJECTTR_IDX_LD + j] = PERTYPE_SPECIFIED;
		    RegisterDataFromInputList(p,
					      (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_LD + j])),
					      VARTOOLS_TYPE_DOUBLE,
					      1, cn, 0, 0, NULL, k,
					      "INJECTTRANSIT_LD");
		    if(k > 0) k++;
		  }
		}
	      else if(!strncmp(argv[i],"ldfix",5) && strlen(argv[i]) == 5)
		{
		  for(j=0;j<c[cn].Injecttransit->Nld;j++)
		    {
		      c[cn].Injecttransit->paramtype[INJECTTR_IDX_LD + j] = PERTYPE_FIX;
		      i++;
		      if(i < argc)
			c[cn].Injecttransit->paramfix[INJECTTR_IDX_LD + j] = atof(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    }
		}
	      else if(!strcmp(argv[i],"ldexpr"))
		{
		  for(j=0;j<c[cn].Injecttransit->Nld;j++)
		    {
		      c[cn].Injecttransit->paramtype[INJECTTR_IDX_LD + j] = PERTYPE_EXPR;
		      i++;
		      if(i >= argc)
			listcommands(argv[iterm],p);
		      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_LD + j]));
		    }
		}
	      else if(!strcmp(argv[i],"ldvar"))
		{
		  for(j=0;j<c[cn].Injecttransit->Nld;j++)
		    {
		      c[cn].Injecttransit->paramtype[INJECTTR_IDX_LD + j] = PERTYPE_VAR;
		      i++;
		      if(i >= argc)
			listcommands(argv[iterm],p);
		      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramvar[INJECTTR_IDX_LD + j]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		    }
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Injecttransit->Nparam = INJECTTR_IDX_LD + c[cn].Injecttransit->Nld;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"dilute", 6) && strlen(argv[i]) == 6)
	      {
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"list", 4) && strlen(argv[i]) == 4) {
		    c[cn].Injecttransit->paramtype[INJECTTR_IDX_DILUTE] = PERTYPE_SPECIFIED;
		    k = 0;
		    i++;
		    if(i < argc) {
		      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			{
			  i++;
			  if(i < argc)
			    k = atoi(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			} else i--;
		    } else i--;
		    RegisterDataFromInputList(p,
					      (void *) (&(c[cn].Injecttransit->paramspec[INJECTTR_IDX_DILUTE])),
					      VARTOOLS_TYPE_DOUBLE,
					      1, cn, 0, 0, NULL, k,
					      "INJECTTRANSIT_DILUTE");

		  }
		  else if(!strncmp(argv[i],"fix", 3) && strlen(argv[i]) == 3) {
		    c[cn].Injecttransit->paramtype[INJECTTR_IDX_DILUTE] = PERTYPE_FIX;
		    i++;
		    if(i < argc)
		      c[cn].Injecttransit->paramfix[INJECTTR_IDX_DILUTE] = atof(argv[i]);
		    else
		      listcommands(argv[iterm],p);
		  }
		  else if(!strcmp(argv[i],"expr"))
		    {
		      c[cn].Injecttransit->paramtype[INJECTTR_IDX_DILUTE] = PERTYPE_EXPR;
		      i++;
		      if(i >= argc) 
			listcommands(argv[iterm],p);
		      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Injecttransit->paramexpr[INJECTTR_IDX_DILUTE]));
		    }
		  else
		    listcommands(argv[iterm],p);
		}
		else
		  listcommands(argv[iterm],p);
	      }
	    else 
	      {
		i--;
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_DILUTE] = PERTYPE_FIX;
		c[cn].Injecttransit->paramfix[INJECTTR_IDX_DILUTE] = 1.0;
	      }
	  }
	  else {
	    i--;
		c[cn].Injecttransit->paramtype[INJECTTR_IDX_DILUTE] = PERTYPE_FIX;
		c[cn].Injecttransit->paramfix[INJECTTR_IDX_DILUTE] = 1.0;
	  }
	  i++;
	  if(i < argc)
	    c[cn].Injecttransit->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Injecttransit->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Injecttransit->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Injecttransit->modelsuffix,".injecttransit.model");
	    }
	  cn++;
	}

      /* -harmonicfilter <\"aov\" | \"ls\" | \"both\" | \"injectharm\" | \"fix\" Nper per1 ... perN | \"list\" Nper [\"column\" col1]> Nharm Nsubharm omodel [modeloutdir] [\"fitonly\"] [\"outampphase\" | \"outampradphase\" | \"outRphi\" | \"outRradphi\"] [\"clip\" val]
         (-Killharm is accepted as a synonym for -harmonicfilter; the output
         column prefix follows the invoking token.) */
      else if((!strncmp(argv[i],"-Killharm",9) && strlen(argv[i]) == 9)
              || (!strcmp(argv[i],"-harmonicfilter")))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_KILLHARM;
	  if((c[cn].Killharm = (_Killharm *) malloc(sizeof(_Killharm))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  /* Record the invoking token so output columns and the model-file
	     suffix follow it. */
	  if(!strcmp(argv[i],"-harmonicfilter")) {
	    snprintf(c[cn].Killharm->column_prefix,
	             sizeof(c[cn].Killharm->column_prefix), "HarmonicFilter");
	  } else {
	    snprintf(c[cn].Killharm->column_prefix,
	             sizeof(c[cn].Killharm->column_prefix), "Killharm");
	  }
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Killharm->pertype = PERTYPE_AOV;
		  c[cn].Killharm->Nper = 1;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOAOV);
		  else
		    c[cn].Killharm->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].Killharm->pertype = PERTYPE_LS;
		  c[cn].Killharm->Nper = 1;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].Killharm->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"both",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Killharm->pertype = PERTYPE_BOTH;
		  c[cn].Killharm->Nper = 2;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBOTH);
		  else
		    c[cn].Killharm->lastaovindex = m;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBOTH);
		  else
		    c[cn].Killharm->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"injectharm",10) && strlen(argv[i]) == 10)
		{
		  c[cn].Killharm->pertype = PERTYPE_INJECTHARM;
		  c[cn].Killharm->Nper = 1;
		  m = -1;
		  /* Get the index for the last injectharm command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_INJECTHARM)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOINJECTHARM);
		  else
		    c[cn].Killharm->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Killharm->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    c[cn].Killharm->Nper = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  if(c[cn].Killharm->Nper <= 0)
		    vt_error(ERR_KILLHARM_WRONGNPER);
		  if((c[cn].Killharm->fixedperiods = (double *) malloc(c[cn].Killharm->Nper * sizeof(double))) == NULL ||
		     (c[cn].Killharm->fixedperiods_source = (int *) malloc(c[cn].Killharm->Nper * sizeof(int))) == NULL ||
		     (c[cn].Killharm->fixedperiods_var = (_Variable **) malloc(c[cn].Killharm->Nper * sizeof(_Variable *))) == NULL ||
		     (c[cn].Killharm->fixedperiods_expr = (_Expression **) malloc(c[cn].Killharm->Nper * sizeof(_Expression *))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  for(j=0;j<c[cn].Killharm->Nper;j++)
		    {
		      i++;
		      if(i >= argc)
			listcommands(argv[iterm],p);
		      if(!strcmp(argv[i],"var")) {
			c[cn].Killharm->fixedperiods_source[j] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
			c[cn].Killharm->fixedperiods_var[j] = NULL;
			c[cn].Killharm->fixedperiods_expr[j] = NULL;
			i++;
			if(i >= argc) listcommands(argv[iterm],p);
			parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Killharm->fixedperiods_var[j]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		      } else if(!strcmp(argv[i],"expr")) {
			c[cn].Killharm->fixedperiods_source[j] = VARTOOLS_SOURCE_EVALEXPRESSION;
			c[cn].Killharm->fixedperiods_var[j] = NULL;
			c[cn].Killharm->fixedperiods_expr[j] = NULL;
			i++;
			if(i >= argc) listcommands(argv[iterm],p);
			parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Killharm->fixedperiods_expr[j]));
		      } else {
			c[cn].Killharm->fixedperiods_source[j] = VARTOOLS_SOURCE_FIXED;
			c[cn].Killharm->fixedperiods_var[j] = NULL;
			c[cn].Killharm->fixedperiods_expr[j] = NULL;
			c[cn].Killharm->fixedperiods[j] = atof(argv[i]);
			if(c[cn].Killharm->fixedperiods[j] <= 0)
			  vt_error(ERR_KILLHARM_NEGATIVEPERIOD);
		      }
		    }
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Killharm->pertype = PERTYPE_SPECIFIED;
		  i++;
		  if(i < argc)
		    c[cn].Killharm->Nper = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  if(c[cn].Killharm->Nper <= 0)
		    vt_error(ERR_KILLHARM_WRONGNPER);
		  k = 0;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6)
			{
			  i++;
			  if(i < argc)
			    k = atoi(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  RegisterDataFromInputList(p, 
					    (void *) &(c[cn].Killharm->periods),
					    VARTOOLS_TYPE_DOUBLE,
					    c[cn].Killharm->Nper,
					    cn, 0, 0, NULL, k, "Killharm_Input_Period");
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Killharm->Nharm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Killharm->Nsubharm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Killharm->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Killharm->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Killharm->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      /* Suffix follows the invoking token (.killharm.model when
	         invoked as -Killharm, .harmonicfilter.model otherwise). */
	      if(!strcmp(c[cn].Killharm->column_prefix, "HarmonicFilter")) {
	        sprintf(c[cn].Killharm->modelsuffix,".harmonicfilter.model");
	      } else {
	        sprintf(c[cn].Killharm->modelsuffix,".killharm.model");
	      }
	    }
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"fitonly",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Killharm->fitonly = 1;
		}
	      else
		{
		  c[cn].Killharm->fitonly = 0;
		  i--;
		}
	    }
	  else
	    {
	      c[cn].Killharm->fitonly = 0;
	      i--;
	    }
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"outampphase",11) && strlen(argv[i]) == 11)
		{
		  c[cn].Killharm->outtype = KILLHARM_OUTTYPE_AMPPHASE;
		}
	      else if(!strncmp(argv[i],"outampradphase",14) && strlen(argv[i]) == 14)
		{
		  c[cn].Killharm->outtype = KILLHARM_OUTTYPE_AMPRADPHASE;
		}
	      else if(!strncmp(argv[i],"outRphi",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Killharm->outtype = KILLHARM_OUTTYPE_RPHI;
		}
	      else if(!strncmp(argv[i],"outRradphi",10) && strlen(argv[i]) == 10)
		{
		  c[cn].Killharm->outtype = KILLHARM_OUTTYPE_RRADPHI;
		}
	      else
		{
		  c[cn].Killharm->outtype = KILLHARM_OUTTYPE_DEFAULT;
		  i--;
		}
	    }
	  else
	    {
	      c[cn].Killharm->outtype = KILLHARM_OUTTYPE_DEFAULT;
	      i--;
	    }

	  c[cn].Killharm->clip = -1.;
	  VT_INIT_PARAM(c[cn].Killharm, clip);
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"clip")) {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      VT_PARSE_DOUBLE(c[cn].Killharm, clip, argv, i);
	    } else {
	      i--;
	    }
	  } else {
	    i--;
	  }
	  cn++;
	}

      /* -Starspot <"aov" | "ls" | "list" ["column" col] | "fix" period | "fixcolumn" <colname | colnum>> a0 b0 alpha0 inc0 chi0 psi00 mconst0 correctlc */
      else if(!strncmp(argv[i],"-Starspot",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_STARSPOT;
	  if((c[cn].Starspot = (_Starspot *) malloc(sizeof(_Starspot))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Starspot->pertype = PERTYPE_AOV;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOAOV);
		  else
		    c[cn].Starspot->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].Starspot->pertype = PERTYPE_LS;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].Starspot->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Starspot->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].Starspot->period)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "STARSPOT_PERIOD");
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Starspot->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].Starspot->fixedperiod = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"var"))
		{
		  c[cn].Starspot->pertype = PERTYPE_VAR;
		  i++;
		  if(i < argc)
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Starspot->fixedperiod_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"expr"))
		{
		  c[cn].Starspot->pertype = PERTYPE_EXPR;
		  i++;
		  if(i < argc)
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Starspot->fixedperiod_expr));
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Starspot->pertype = PERTYPE_FIXCOLUMN;
		  i++;
		  if(i < argc)
		    increaselinkedcols(p, &(c[cn].Starspot->linkedcolumn), argv[i], cn);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, a0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, b0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, alpha0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, inclination0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, chi0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, psi00, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].Starspot, mconst0, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitP = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fita = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitb = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitalpha = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fiti = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitchi = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitpsi0 = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->fitmconst = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Starspot->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Starspot->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Starspot->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Starspot->modelsuffix,".starspot.model");
	    }
	  cn++;
	} 

      /* -stats var1,var2,... stats1,stats2,... [\"maskpoints\" maskvar] */
      else if(!strcmp(argv[i],"-stats"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_STATS;
	  if((c[cn].Stats = (_Stats *) malloc(sizeof(_Stats))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParseStatsCommand(&i, argc, argv, p, c[cn].Stats))
	    listcommands(argv[iterm],p);
	  cn++;
	}

#ifdef _HAVE_GSL
      /* -FFT input_real_var input_imag_var output_real_var output_imag_var */
      else if(!strcmp(argv[i],"-FFT"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_FFT;
	  if((c[cn].FFT = (_FFT *) malloc(sizeof(_FFT))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].FFT->isforward = 1;
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParseFFTCommand(&i, argc, argv, p, c[cn].FFT))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -IFFT input_real_var input_imag_var output_real_var output_imag_var */
      else if(!strcmp(argv[i],"-IFFT"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_FFT;
	  if((c[cn].FFT = (_FFT *) malloc(sizeof(_FFT))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].FFT->isforward = 0;
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParseFFTCommand(&i, argc, argv, p, c[cn].FFT))
	    listcommands(argv[iterm],p);
	  cn++;
	}
#endif

      /* -BLS < \"r\" <\"var\" rminvar | \"expr\" rminexpr | rmin> <\"var\" rmaxvar | \"expr\" rmaxexpr | rmax> | \"q\" <\"var\" qminvar | \"expr\" qminexpr | qmin> <\"var\" qmaxvar | \"expr\" qmaxexpr | qmax> | \"density\" <\"var\" rhovar | \"expr\" rhoexpr | rho> <\"var\" min_expected_duration_frac_var | \"expr\" min_expected_duration_frac_expr | min_expected_duration_frac> <\"var\" max_expected_duration_frac_var | \"expr\" max_expected_duration_frac_expr | max_expected_duration_frac> > <\"var\" minpervar | \"expr\" minperexpr | minper> <\"var\" maxpervar | \"expr\" maxperexpr | maxper> <\"nf\" <\"var\" nfreqvar | \"expr\" nfreqexpr | nfreq> | \"df\" <\"var\" dfvar | \"expr\" dfexpr | df> | \"optimal\" <\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>> <\"var\" nbinsvar | \"expr\" nbinsexpr | nbins> timezone Npeak outperiodogram [outdir] omodel [modeloutdir] correctlc [\"extraparams\"] [\"fittrap\"] [\"nobinnedrms\"] [\"ophcurve\" phmin phmax phstep] [\"ojdcurve\" jdstep] [\"stepP\" | \"steplogP\"] [\"adjust-qmin-by-mindt\" [\"reduce-nbins\"]] [\"reportharmonics\"] [\"maskpoints\" maskvar]*/
      else if(!strncmp(argv[i],"-BLS",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_BLS;
	  if((c[cn].Bls = (_Bls *) malloc(sizeof(_Bls))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"r",1) && strlen(argv[i]) == 1)
		{
		  c[cn].Bls->rflag = 1;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->rmin_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->rmin_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->rmin_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->rmin_expr));
		  }
		  else {
		    c[cn].Bls->rmin_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->rmin = atof(argv[i]);
		  }

		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->rmax_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->rmax_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->rmax_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->rmax_expr));
		  }
		  else {
		    c[cn].Bls->rmax_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->rmax = atof(argv[i]);
		  }
		}
      	      else if(!strncmp(argv[i],"q",1) && strlen(argv[i]) == 1)
		{
		  c[cn].Bls->rflag = 0;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->qmin_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->qmin_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->qmin_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->qmin_expr));
		  }
		  else {
		    c[cn].Bls->qmin_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->qmin = atof(argv[i]);
		  }

		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->qmax_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->qmax_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->qmax_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->qmax_expr));
		  }
		  else {
		    c[cn].Bls->qmax_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->qmax = atof(argv[i]);
		  }
		}
	      else if(!strcmp(argv[i],"density"))
		{
		  c[cn].Bls->rflag = 2;
		  
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->rho_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->rho_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->rho_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->rho_expr));
		  }
		  else {
		    c[cn].Bls->rho_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->rho = atof(argv[i]);
		  }

		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->minexpdurfrac_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->minexpdurfrac_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->minexpdurfrac_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->minexpdurfrac_expr));
		  }
		  else {
		    c[cn].Bls->minexpdurfrac_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->minexpdurfrac = atof(argv[i]);
		  }
		  
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"var")) {
		    c[cn].Bls->maxexpdurfrac_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->maxexpdurfrac_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].Bls->maxexpdurfrac_source = VARTOOLS_SOURCE_EVALEXPRESSION;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->maxexpdurfrac_expr));
		  }
		  else {
		    c[cn].Bls->maxexpdurfrac_source = VARTOOLS_SOURCE_FIXED;
		    c[cn].Bls->maxexpdurfrac = atof(argv[i]);
		  }


		  /*if(i < argc)
		    c[cn].Bls->rho = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Bls->rmin = pow(((0.0848203*atof(argv[i])*pow(c[cn].Bls->rho,(-1.0/3.0)))/0.076),1.5);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].Bls->rmax = pow(((0.0848203*atof(argv[i])*pow(c[cn].Bls->rho,(-1.0/3.0)))/0.076),1.5);
		  else
		  listcommands(argv[iterm],p);*/
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Bls->minper_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->minper_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Bls->minper_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->minper_expr));
	  }
	  else {
	    c[cn].Bls->minper_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Bls->minper = atof(argv[i]);
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Bls->maxper_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->maxper_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Bls->maxper_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->maxper_expr));
	  }
	  else {
	    c[cn].Bls->maxper_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Bls->maxper = atof(argv[i]);
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"df")) {
	    c[cn].Bls->isdf_specified = 1;

	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"var")) {
	      c[cn].Bls->df_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->df_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	    }
	    else if(!strcmp(argv[i],"expr")) {
	      c[cn].Bls->df_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->df_expr));
	    }
	    else {
	      c[cn].Bls->df_source = VARTOOLS_SOURCE_FIXED;
	      c[cn].Bls->df = atof(argv[i]);
	    }
	  }
	  else if(!strcmp(argv[i],"optimal")) {
	    c[cn].Bls->isdf_specified = 2;
	    if(c[cn].Bls->rflag != 2) {
	      vt_error(ERR_BLS_OPTIMAL_MUSTUSEDENSITY);
	    }
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if(!strcmp(argv[i],"var")) {
	      c[cn].Bls->subsample_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->subsample_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	    }
	    else if(!strcmp(argv[i],"expr")) {
	      c[cn].Bls->subsample_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->subsample_expr));
	    }
	    else {
	      c[cn].Bls->subsample_source = VARTOOLS_SOURCE_FIXED;
	      c[cn].Bls->subsample = atof(argv[i]);
	    }
	  } else {
	    c[cn].Bls->isdf_specified = 0;
	    if(!strcmp(argv[i],"nf")) {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	    }
	    if(!strcmp(argv[i],"var")) {
	      c[cn].Bls->nf_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->nf_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
	    }
	    else if(!strcmp(argv[i],"expr")) {
	      c[cn].Bls->nf_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->nf_expr));
	    }
	    else {
	      c[cn].Bls->nf_source = VARTOOLS_SOURCE_FIXED;
	      c[cn].Bls->nf = atoi(argv[i]);
	    }
	  }

#ifndef PARALLEL
	  c[cn].Bls->p = NULL;
	  c[cn].Bls->sizepvec = 0;
/*	  if((c[cn].Bls->p = (double *) malloc((c[cn].Bls->nf+1)*sizeof(double))) == NULL)
	    error(ERR_MEMALLOC);*/
#endif
	  /*c[cn].Bls->df = ((1./c[cn].Bls->minper) - (1./c[cn].Bls->maxper)) / (c[cn].Bls->nf - 1);*/
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"var")) {
	    c[cn].Bls->nbins_source = VARTOOLS_SOURCE_EXISTINGVARIABLE;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->nbins_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_NUMERIC);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].Bls->nbins_source = VARTOOLS_SOURCE_EVALEXPRESSION;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Bls->nbins_expr));
	  }
	  else {
	    c[cn].Bls->nbins_source = VARTOOLS_SOURCE_FIXED;
	    c[cn].Bls->nbins = atoi(argv[i]);
	  }

	  i++;
	  if(i < argc)
	    c[cn].Bls->timezone = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Bls->Npeak = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Bls->operiodogram = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Bls->operiodogram)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Bls->outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Bls->suffix,".bls");
	    }
	  i++;
	  if(i < argc)
	    c[cn].Bls->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Bls->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Bls->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Bls->modelsuffix,".bls.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].Bls->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Bls->extraparams = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"extraparams")) {
	      c[cn].Bls->extraparams = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->fittrap = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fittrap")) {
	      c[cn].Bls->fittrap = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->nobinnedrms = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"nobinnedrms")) {
	      c[cn].Bls->nobinnedrms = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->ophcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ophcurve")) {
	      c[cn].Bls->ophcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].Bls->ophcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Bls->ophcurvesuffix,".bls.phcurve");
	      i++;
	      if(i < argc)
		c[cn].Bls->phmin = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].Bls->phmax = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].Bls->phstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->ojdcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ojdcurve")) {
	      c[cn].Bls->ojdcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].Bls->ojdcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Bls->ojdcurvesuffix,".bls.jdcurve");
	      i++;
	      if(i < argc)
		c[cn].Bls->jdstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->freqsteptype = VARTOOLS_FREQSTEPTYPE_FREQ;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"stepP")) {
	      c[cn].Bls->freqsteptype = VARTOOLS_FREQSTEPTYPE_PERIOD;
	      c[cn].Bls->df = (c[cn].Bls->maxper - c[cn].Bls->minper)/ (c[cn].Bls->nf - 1);
	    }
	    else if(!strcmp(argv[i],"steplogP")) {
	      c[cn].Bls->freqsteptype = VARTOOLS_FREQSTEPTYPE_LOGPERIOD;
	      c[cn].Bls->df = (log(c[cn].Bls->maxper) - log(c[cn].Bls->minper))/ (c[cn].Bls->nf - 1);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->adjust_qmin_mindt = 0;
	  c[cn].Bls->reduce_nb = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"adjust-qmin-by-mindt")) {
	      c[cn].Bls->adjust_qmin_mindt = 1;
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"reduce-nbins")) {
		  c[cn].Bls->reduce_nb = 1;
		} 
		else
		  i--;
	      }
	      else
		i--;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Bls->reportharmonics = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"reportharmonics")) {
	      c[cn].Bls->reportharmonics = 1;
	      }
	    else
	      i--;
	  }
	  else
	    i--;
	  /* mergepeakdf: frequency-resolution factor used to decide whether two
	     spectrum peaks are the same detection.  Absent => fixed factor 1.0
	     (Df = 1/T, the Rayleigh resolution).  "transit" mult => Df = mult*q/T
	     using the per-candidate fitted transit width q; a bare number => Df =
	     factor/T. */
	  c[cn].Bls->mergepeakdf_mode = 0;
	  c[cn].Bls->mergepeakdf_val = 1.0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"mergepeakdf")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"transit")) {
		c[cn].Bls->mergepeakdf_mode = 1;
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].Bls->mergepeakdf_val = atof(argv[i]);
		if(c[cn].Bls->mergepeakdf_val <= 0.0) {
		  fprintf(stderr,"-BLS: 'mergepeakdf transit' multiplier must be a positive number; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
	      } else {
		c[cn].Bls->mergepeakdf_mode = 0;
		c[cn].Bls->mergepeakdf_val = atof(argv[i]);
		if(c[cn].Bls->mergepeakdf_val <= 0.0) {
		  fprintf(stderr,"-BLS: 'mergepeakdf' factor must be a positive number, or use 'transit <mult>'; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
	      }
	    } else
	      i--;
	  } else
	    i--;
	  /* medsn [medwindow <c/d>] [fixedsteps] [innerN <n>] [outerN <n>] [useforpeaks]:
	     median-filter S/N method.  Detrend the SR spectrum with a moving
	     median (window medfiltsn_window c/d, default 0.5) and report, for
	     each peak, (peak_resid - local_mean)/(1.4826*MAD(resid)); local_mean
	     is over innerN/T<|f-f_peak|<outerN/T (defaults 5,100).  useforpeaks
	     ranks/selects peaks by this S/N. */
	  c[cn].Bls->domedfiltsn = 0;
	  c[cn].Bls->medfiltsn_forpeaks = 0;
	  c[cn].Bls->medfiltsn_window = 0.5;
	  c[cn].Bls->medfiltsn_fixedsteps = 0;
	  c[cn].Bls->medfiltsn_innerN = 5.0;
	  c[cn].Bls->medfiltsn_outerN = 100.0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"medsn")) {
	      c[cn].Bls->domedfiltsn = 1;
	      i++;
	      if(i < argc && !strcmp(argv[i],"medwindow")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].Bls->medfiltsn_window = atof(argv[i]);
		if(c[cn].Bls->medfiltsn_window <= 0.0) {
		  fprintf(stderr,"-BLS: 'medsn medwindow' must be a positive number (c/d); got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"fixedsteps")) {
		c[cn].Bls->medfiltsn_fixedsteps = 1;
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"innerN")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].Bls->medfiltsn_innerN = atof(argv[i]);
		if(c[cn].Bls->medfiltsn_innerN < 0.0) {
		  fprintf(stderr,"-BLS: 'medsn innerN' must be non-negative; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"outerN")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].Bls->medfiltsn_outerN = atof(argv[i]);
		if(c[cn].Bls->medfiltsn_outerN <= c[cn].Bls->medfiltsn_innerN) {
		  fprintf(stderr,"-BLS: 'medsn outerN' must exceed innerN; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"useforpeaks")) {
		c[cn].Bls->medfiltsn_forpeaks = 1;
		i++;
	      }
	      i--;
	    } else
	      i--;
	  } else
	    i--;
	  c[cn].Bls->usemask = 0;
	  c[cn].Bls->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Bls->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Bls->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -BLSFixPer <\"aov\" | \"ls\" | \"list\" [\"column\" col] | \"fix\" period | \"fixcolumn\" <colname | colnum> | \"expr\" expr> <\"r\" rmin rmax | \"q\" qmin qmax > nbins timezone omodel [model_outdir] correctlc [\"fittrap\"] [\"maskpoints\" maskvar] */
      else if(!strncmp(argv[i],"-BLSFixPer",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_FIXPERBLS;
	  if((c[cn].BlsFixPer = (_BlsFixPer *) malloc(sizeof(_BlsFixPer))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_AOV;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOAOV);
		  else
		    c[cn].BlsFixPer->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_LS;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].BlsFixPer->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].BlsFixPer->period)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "BLSFIXPER_PERIOD");
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].BlsFixPer->perfix = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"fixcolumn"))
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_FIXCOLUMN;
		  i++;
		  if(i < argc)
		    increaselinkedcols(p, &(c[cn].BlsFixPer->linkedcolumn), argv[i], cn);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"expr"))
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_EXPR;
		  i++;
		  if(i < argc)
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPer->perexpr));
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"r",1) && strlen(argv[i]) == 1)
		{
		  c[cn].BlsFixPer->rflag = 1;
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->rmin = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->rmax = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"q",1) && strlen(argv[i]) == 1)
		{
		  c[cn].BlsFixPer->rflag = 0;
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->qmin = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->qmax = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->nbins = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->timezone = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].BlsFixPer->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixPer->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixPer->modelsuffix,".blsfixper.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].BlsFixPer->fittrap = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"fittrap")) {
		c[cn].BlsFixPer->fittrap = 1;
	      }
	      else
		i--;
	    }
	  else
	    i--;
	  c[cn].BlsFixPer->usemask = 0;
	  c[cn].BlsFixPer->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].BlsFixPer->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPer->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}

      /* -BLSFixDurTc <\"duration\" < \"fix\" dur | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] >> <\"Tc\" < \"fix\" tcval | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] >> [ \"fixdepth\" <\"fix\" depth | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] [ \"qgress\" <\"fix\" depth | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col]] ] minper maxper nfreq nbins timezone Npeak outperiodogram [outdir] omodel [modeloutdir] correctlc [\"fittrap\"] [\"nobinnedrms\"] [\"ophcurve\" phmin phmax phstep] [\"ojdcurve\" jdstep] [\"maskpoints\" maskvar] */

      else if(!strcmp(argv[i],"-BLSFixDurTc"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_BLSFIXDURTC;
	  if((c[cn].BlsFixDurTc = (_BlsFixDurTc *) malloc(sizeof(_BlsFixDurTc))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(strcmp(argv[i],"duration"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].BlsFixDurTc->durtype = PERTYPE_FIX;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].BlsFixDurTc->fixdur = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].BlsFixDurTc->durtype = PERTYPE_VAR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixdur_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].BlsFixDurTc->durtype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixdur_expr));
	  }
	  else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].BlsFixDurTc->durtype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].BlsFixDurTc->fixdur_linkedcolumn), argv[i], cn);
	  }
	  else if(!strcmp(argv[i],"list")) {
	    c[cn].BlsFixDurTc->durtype = PERTYPE_SPECIFIED;
	    k = 0;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	    RegisterDataFromInputList(p,
				      (void *) (&(c[cn].BlsFixDurTc->inputdur)),
				      VARTOOLS_TYPE_DOUBLE,
				      0, cn, 0, 0, NULL, k,
				      "BLSFIXDURPHASE_DURATION");
	  }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(strcmp(argv[i],"Tc"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].BlsFixDurTc->TCtype = PERTYPE_FIX;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].BlsFixDurTc->fixTC = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].BlsFixDurTc->TCtype = PERTYPE_VAR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixTC_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].BlsFixDurTc->TCtype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixTC_expr));
	  }
	  else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].BlsFixDurTc->TCtype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].BlsFixDurTc->fixTC_linkedcolumn), argv[i], cn);
	  }
	  else if(!strcmp(argv[i],"list")) {
	    c[cn].BlsFixDurTc->TCtype = PERTYPE_SPECIFIED;
	    k = 0;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	    RegisterDataFromInputList(p,
				      (void *) (&(c[cn].BlsFixDurTc->inputTC)),
				      VARTOOLS_TYPE_DOUBLE,
				      0, cn, 0, 0, NULL, k,
				      "BLSFIXDURPHASE_TC");
	  }
	  else
	    listcommands(argv[iterm],p);

	  c[cn].BlsFixDurTc->fixdepth = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fixdepth")) {
	      c[cn].BlsFixDurTc->fixdepth = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"fix")) {
		c[cn].BlsFixDurTc->depthtype = PERTYPE_FIX;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		c[cn].BlsFixDurTc->fixdepthval = atof(argv[i]);
	      }
	      else if(!strcmp(argv[i],"var")) {
		c[cn].BlsFixDurTc->depthtype = PERTYPE_VAR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixdepthval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      }
	      else if(!strcmp(argv[i],"expr")) {
		c[cn].BlsFixDurTc->depthtype = PERTYPE_EXPR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->fixdepthval_expr));
	      }
	      else if(!strcmp(argv[i],"fixcolumn")) {
		c[cn].BlsFixDurTc->depthtype = PERTYPE_FIXCOLUMN;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		increaselinkedcols(p, &(c[cn].BlsFixDurTc->fixdepth_linkedcolumn), argv[i], cn);
	      }
	      else if(!strcmp(argv[i],"list")) {
		c[cn].BlsFixDurTc->depthtype = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strcmp(argv[i],"column")) {
		    i++;
		    if(i < argc)
		      k = atoi(argv[i]);
		    else
		      listcommands(argv[iterm],p);
		  } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].BlsFixDurTc->inputdepth)),
				      VARTOOLS_TYPE_DOUBLE,
					  0, cn, 0, 0, NULL, k,
					  "BLSFIXDURPHASE_DEPTH");
	      }
	      else
		listcommands(argv[iterm],p);
	      
	      c[cn].BlsFixDurTc->qgresstype = PERTYPE_FIX;
	      c[cn].BlsFixDurTc->qgressval = 0.0;
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"qgress")) {
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"fix")) {
		    c[cn].BlsFixDurTc->qgresstype = PERTYPE_FIX;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    c[cn].BlsFixDurTc->qgressval = atof(argv[i]);
		  }
		  else if(!strcmp(argv[i],"var")) {
		    c[cn].BlsFixDurTc->qgresstype = PERTYPE_VAR;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->qgressval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].BlsFixDurTc->qgresstype = PERTYPE_EXPR;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->qgressval_expr));
		  }
		  else if(!strcmp(argv[i],"fixcolumn")) {
		    c[cn].BlsFixDurTc->qgresstype = PERTYPE_FIXCOLUMN;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    increaselinkedcols(p, &(c[cn].BlsFixDurTc->fixqgress_linkedcolumn), argv[i], cn);
		  }
		  else if(!strcmp(argv[i],"list")) {
		    c[cn].BlsFixDurTc->qgresstype = PERTYPE_SPECIFIED;
		    k = 0;
		    i++;
		    if(i < argc) {
		      if(!strcmp(argv[i],"column")) {
			i++;
			if(i < argc)
			  k = atoi(argv[i]);
			else
			  listcommands(argv[iterm],p);
		      } else i--;
		    } else i--;
		    RegisterDataFromInputList(p,
					      (void *) (&(c[cn].BlsFixDurTc->inputqgress)),
					      VARTOOLS_TYPE_DOUBLE,
					      0, cn, 0, 0, NULL, k,
					      "BLSFIXDURPHASE_DEPTH");
		  }
		  else
		    listcommands(argv[iterm],p);
		} else 
		  i--;
	      } else
		i--;
	    } else 
	      i--;
	  } else
	    i--;
	  

	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].BlsFixDurTc, minper, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].BlsFixDurTc, maxper, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    VT_PARSE_INT(c[cn].BlsFixDurTc, nf, argv, i);
	  else
	    listcommands(argv[iterm],p);
#ifndef PARALLEL
	  c[cn].BlsFixDurTc->p = NULL;
	  c[cn].BlsFixDurTc->size_p = 0;
#endif
	  /* df is pre-computed only when all three of minper, maxper, nf are fixed;
	     otherwise it is recomputed per-LC at runtime. */
	  if(c[cn].BlsFixDurTc->minper_source == VARTOOLS_SOURCE_FIXED &&
	     c[cn].BlsFixDurTc->maxper_source == VARTOOLS_SOURCE_FIXED &&
	     c[cn].BlsFixDurTc->nf_source == VARTOOLS_SOURCE_FIXED)
	    c[cn].BlsFixDurTc->df = ((1./c[cn].BlsFixDurTc->minper) - (1./c[cn].BlsFixDurTc->maxper)) / (c[cn].BlsFixDurTc->nf - 1);
	  else
	    c[cn].BlsFixDurTc->df = 0.;
	  i++;
	  if(i < argc)
	    c[cn].BlsFixDurTc->timezone = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixDurTc->Npeak = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixDurTc->operiodogram = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].BlsFixDurTc->operiodogram)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixDurTc->outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixDurTc->suffix,".blsfixdurtc");
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixDurTc->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].BlsFixDurTc->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixDurTc->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixDurTc->modelsuffix,".blsfixdurtc.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixDurTc->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].BlsFixDurTc->fittrap = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fittrap")) {
	      c[cn].BlsFixDurTc->fittrap = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].BlsFixDurTc->ophcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ophcurve")) {
	      c[cn].BlsFixDurTc->ophcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixDurTc->ophcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixDurTc->ophcurvesuffix,".blsfixdurtc.phcurve");
	      i++;
	      if(i < argc)
		c[cn].BlsFixDurTc->phmin = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].BlsFixDurTc->phmax = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].BlsFixDurTc->phstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].BlsFixDurTc->ojdcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ojdcurve")) {
	      c[cn].BlsFixDurTc->ojdcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixDurTc->ojdcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixDurTc->ojdcurvesuffix,".blsfixdurtc.jdcurve");
	      i++;
	      if(i < argc)
		c[cn].BlsFixDurTc->jdstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  /* mergepeakdf: see -BLS.  Absent => Df = 1/T; "transit" mult =>
	     Df = mult*q/T; bare number => Df = factor/T. */
	  c[cn].BlsFixDurTc->mergepeakdf_mode = 0;
	  c[cn].BlsFixDurTc->mergepeakdf_val = 1.0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"mergepeakdf")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"transit")) {
		c[cn].BlsFixDurTc->mergepeakdf_mode = 1;
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].BlsFixDurTc->mergepeakdf_val = atof(argv[i]);
		if(c[cn].BlsFixDurTc->mergepeakdf_val <= 0.0) {
		  fprintf(stderr,"-BLSFixDurTc: 'mergepeakdf transit' multiplier must be a positive number; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
	      } else {
		c[cn].BlsFixDurTc->mergepeakdf_mode = 0;
		c[cn].BlsFixDurTc->mergepeakdf_val = atof(argv[i]);
		if(c[cn].BlsFixDurTc->mergepeakdf_val <= 0.0) {
		  fprintf(stderr,"-BLSFixDurTc: 'mergepeakdf' factor must be a positive number, or use 'transit <mult>'; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
	      }
	    } else
	      i--;
	  } else
	    i--;
	  /* medsn [medwindow <c/d>] [fixedsteps] [innerN <n>] [outerN <n>] [useforpeaks]:
	     median-filter S/N method; see -BLS. */
	  c[cn].BlsFixDurTc->domedfiltsn = 0;
	  c[cn].BlsFixDurTc->medfiltsn_forpeaks = 0;
	  c[cn].BlsFixDurTc->medfiltsn_window = 0.5;
	  c[cn].BlsFixDurTc->medfiltsn_fixedsteps = 0;
	  c[cn].BlsFixDurTc->medfiltsn_innerN = 5.0;
	  c[cn].BlsFixDurTc->medfiltsn_outerN = 100.0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"medsn")) {
	      c[cn].BlsFixDurTc->domedfiltsn = 1;
	      i++;
	      if(i < argc && !strcmp(argv[i],"medwindow")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].BlsFixDurTc->medfiltsn_window = atof(argv[i]);
		if(c[cn].BlsFixDurTc->medfiltsn_window <= 0.0) {
		  fprintf(stderr,"-BLSFixDurTc: 'medsn medwindow' must be a positive number (c/d); got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"fixedsteps")) {
		c[cn].BlsFixDurTc->medfiltsn_fixedsteps = 1;
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"innerN")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].BlsFixDurTc->medfiltsn_innerN = atof(argv[i]);
		if(c[cn].BlsFixDurTc->medfiltsn_innerN < 0.0) {
		  fprintf(stderr,"-BLSFixDurTc: 'medsn innerN' must be non-negative; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"outerN")) {
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		c[cn].BlsFixDurTc->medfiltsn_outerN = atof(argv[i]);
		if(c[cn].BlsFixDurTc->medfiltsn_outerN <= c[cn].BlsFixDurTc->medfiltsn_innerN) {
		  fprintf(stderr,"-BLSFixDurTc: 'medsn outerN' must exceed innerN; got '%s'\n", argv[i]);
		  listcommands(argv[iterm],p);
		}
		i++;
	      }
	      if(i < argc && !strcmp(argv[i],"useforpeaks")) {
		c[cn].BlsFixDurTc->medfiltsn_forpeaks = 1;
		i++;
	      }
	      i--;
	    } else
	      i--;
	  } else
	    i--;
	  c[cn].BlsFixDurTc->usemask = 0;
	  c[cn].BlsFixDurTc->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].BlsFixDurTc->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixDurTc->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else
	    i--;
	  cn++;
	}
      else if(!strncmp(argv[i],"-BLSFixPer",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_FIXPERBLS;
	  if((c[cn].BlsFixPer = (_BlsFixPer *) malloc(sizeof(_BlsFixPer))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_AOV;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOAOV);
		  else
		    c[cn].BlsFixPer->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_LS;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].BlsFixPer->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].BlsFixPer->period)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "BLSFIXPER_PERIOD");
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].BlsFixPer->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].BlsFixPer->perfix = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"r",1) && strlen(argv[i]) == 1)
		{
		  c[cn].BlsFixPer->rflag = 1;
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->rmin = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->rmax = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"q",1) && strlen(argv[i]) == 1)
		{
		  c[cn].BlsFixPer->rflag = 0;
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->qmin = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].BlsFixPer->qmax = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->nbins = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->timezone = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].BlsFixPer->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixPer->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixPer->modelsuffix,".blsfixper.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPer->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].BlsFixPer->fittrap = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"fittrap")) {
		c[cn].BlsFixPer->fittrap = 1;
	      }
	      else
		i--;
	    }
	  else
	    i--;
	  cn++;
	}

      /* -BLSFixPerDurTc <\"period\" <\"fix\" per | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] >> <\"duration\" < \"fix\" dur | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] >> <\"Tc\" < \"fix\" tcval | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] >> [ \"fixdepth\" <\"fix\" depth | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col] [ \"qgress\" <\"fix\" depth | \"fixcolumn\" < colname | colnum > | \"list\" [\"column\" col]] ] timezone omodel [modeloutdir] correctlc [\"fittrap\"] [\"ophcurve\" phmin phmax phstep] [\"ojdcurve\" jdstep] [\"maskpoints\" maskvar] */

      else if(!strcmp(argv[i],"-BLSFixPerDurTc"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].require_distinct = 1;
	  c[cn].cnum = CNUM_BLSFIXPERDURTC;
	  if((c[cn].BlsFixPerDurTc = (_BlsFixPerDurTc *) malloc(sizeof(_BlsFixPerDurTc))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(strcmp(argv[i],"period"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].BlsFixPerDurTc->pertype = PERTYPE_FIX;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].BlsFixPerDurTc->fixper = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].BlsFixPerDurTc->pertype = PERTYPE_VAR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixper_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].BlsFixPerDurTc->pertype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixper_expr));
	  }
	  else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].BlsFixPerDurTc->pertype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].BlsFixPerDurTc->fixper_linkedcolumn), argv[i], cn);
	  }
	  else if(!strcmp(argv[i],"list")) {
	    c[cn].BlsFixPerDurTc->pertype = PERTYPE_SPECIFIED;
	    k = 0;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	    RegisterDataFromInputList(p,
				      (void *) (&(c[cn].BlsFixPerDurTc->inputper)),
				      VARTOOLS_TYPE_DOUBLE,
				      0, cn, 0, 0, NULL, k,
				      "BLSFIXPERDURPHASE_PERIOD");
	  }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(strcmp(argv[i],"duration"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].BlsFixPerDurTc->durtype = PERTYPE_FIX;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].BlsFixPerDurTc->fixdur = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].BlsFixPerDurTc->durtype = PERTYPE_VAR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixdur_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].BlsFixPerDurTc->durtype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixdur_expr));
	  }
	  else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].BlsFixPerDurTc->durtype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].BlsFixPerDurTc->fixdur_linkedcolumn), argv[i], cn);
	  }
	  else if(!strcmp(argv[i],"list")) {
	    c[cn].BlsFixPerDurTc->durtype = PERTYPE_SPECIFIED;
	    k = 0;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	    RegisterDataFromInputList(p,
				      (void *) (&(c[cn].BlsFixPerDurTc->inputdur)),
				      VARTOOLS_TYPE_DOUBLE,
				      0, cn, 0, 0, NULL, k,
				      "BLSFIXPERDURPHASE_DURATION");
	  }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(strcmp(argv[i],"Tc"))
	    listcommands(argv[iterm],p);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"fix")) {
	    c[cn].BlsFixPerDurTc->TCtype = PERTYPE_FIX;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    c[cn].BlsFixPerDurTc->fixTC = atof(argv[i]);
	  }
	  else if(!strcmp(argv[i],"var")) {
	    c[cn].BlsFixPerDurTc->TCtype = PERTYPE_VAR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixTC_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	  }
	  else if(!strcmp(argv[i],"expr")) {
	    c[cn].BlsFixPerDurTc->TCtype = PERTYPE_EXPR;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixTC_expr));
	  }
	  else if(!strcmp(argv[i],"fixcolumn")) {
	    c[cn].BlsFixPerDurTc->TCtype = PERTYPE_FIXCOLUMN;
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    increaselinkedcols(p, &(c[cn].BlsFixPerDurTc->fixTC_linkedcolumn), argv[i], cn);
	  }
	  else if(!strcmp(argv[i],"list")) {
	    c[cn].BlsFixPerDurTc->TCtype = PERTYPE_SPECIFIED;
	    k = 0;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"column")) {
		i++;
		if(i < argc)
		  k = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
	      } else i--;
	    } else i--;
	    RegisterDataFromInputList(p,
				      (void *) (&(c[cn].BlsFixPerDurTc->inputTC)),
				      VARTOOLS_TYPE_DOUBLE,
				      0, cn, 0, 0, NULL, k,
				      "BLSFIXPERDURPHASE_TC");
	  }
	  else
	    listcommands(argv[iterm],p);

	  c[cn].BlsFixPerDurTc->fixdepth = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fixdepth")) {
	      c[cn].BlsFixPerDurTc->fixdepth = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"fix")) {
		c[cn].BlsFixPerDurTc->depthtype = PERTYPE_FIX;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		c[cn].BlsFixPerDurTc->fixdepthval = atof(argv[i]);
	      }
	      else if(!strcmp(argv[i],"var")) {
		c[cn].BlsFixPerDurTc->depthtype = PERTYPE_VAR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixdepthval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      }
	      else if(!strcmp(argv[i],"expr")) {
		c[cn].BlsFixPerDurTc->depthtype = PERTYPE_EXPR;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->fixdepthval_expr));
	      }
	      else if(!strcmp(argv[i],"fixcolumn")) {
		c[cn].BlsFixPerDurTc->depthtype = PERTYPE_FIXCOLUMN;
		i++;
		if(i >= argc)
		  listcommands(argv[iterm],p);
		increaselinkedcols(p, &(c[cn].BlsFixPerDurTc->fixdepth_linkedcolumn), argv[i], cn);
	      }
	      else if(!strcmp(argv[i],"list")) {
		c[cn].BlsFixPerDurTc->depthtype = PERTYPE_SPECIFIED;
		k = 0;
		i++;
		if(i < argc) {
		  if(!strcmp(argv[i],"column")) {
		    i++;
		    if(i < argc)
		      k = atoi(argv[i]);
		    else
		      listcommands(argv[iterm],p);
		  } else i--;
		} else i--;
		RegisterDataFromInputList(p,
					  (void *) (&(c[cn].BlsFixPerDurTc->inputdepth)),
				      VARTOOLS_TYPE_DOUBLE,
					  0, cn, 0, 0, NULL, k,
					  "BLSFIXPERDURPHASE_DEPTH");
	      }
	      else
		listcommands(argv[iterm],p);
	      
	      c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_FIX;
	      c[cn].BlsFixPerDurTc->qgressval = 0.0;
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"qgress")) {
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  if(!strcmp(argv[i],"fix")) {
		    c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_FIX;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    c[cn].BlsFixPerDurTc->qgressval = atof(argv[i]);
		  }
		  else if(!strcmp(argv[i],"var")) {
		    c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_VAR;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->qgressval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  }
		  else if(!strcmp(argv[i],"expr")) {
		    c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_EXPR;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->qgressval_expr));
		  }
		  else if(!strcmp(argv[i],"fixcolumn")) {
		    c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_FIXCOLUMN;
		    i++;
		    if(i >= argc)
		      listcommands(argv[iterm],p);
		    increaselinkedcols(p, &(c[cn].BlsFixPerDurTc->fixqgress_linkedcolumn), argv[i], cn);
		  }
		  else if(!strcmp(argv[i],"list")) {
		    c[cn].BlsFixPerDurTc->qgresstype = PERTYPE_SPECIFIED;
		    k = 0;
		    i++;
		    if(i < argc) {
		      if(!strcmp(argv[i],"column")) {
			i++;
			if(i < argc)
			  k = atoi(argv[i]);
			else
			  listcommands(argv[iterm],p);
		      } else i--;
		    } else i--;
		    RegisterDataFromInputList(p,
					      (void *) (&(c[cn].BlsFixPerDurTc->inputqgress)),
					      VARTOOLS_TYPE_DOUBLE,
					      0, cn, 0, 0, NULL, k,
					      "BLSFIXPERDURPHASE_DEPTH");
		  }
		  else
		    listcommands(argv[iterm],p);
		} else 
		  i--;
	      } else
		i--;
	    } else 
	      i--;
	  } else
	    i--;
	  

	  i++;
	  if(i < argc)
	    c[cn].BlsFixPerDurTc->timezone = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPerDurTc->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].BlsFixPerDurTc->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixPerDurTc->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixPerDurTc->modelsuffix,".blsfixperdurtc.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].BlsFixPerDurTc->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].BlsFixPerDurTc->fittrap = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fittrap")) {
	      c[cn].BlsFixPerDurTc->fittrap = 1;
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].BlsFixPerDurTc->ophcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ophcurve")) {
	      c[cn].BlsFixPerDurTc->ophcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixPerDurTc->ophcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixPerDurTc->ophcurvesuffix,".blsfixperdurtc.phcurve");
	      i++;
	      if(i < argc)
		c[cn].BlsFixPerDurTc->phmin = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].BlsFixPerDurTc->phmax = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].BlsFixPerDurTc->phstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].BlsFixPerDurTc->ojdcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ojdcurve")) {
	      c[cn].BlsFixPerDurTc->ojdcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].BlsFixPerDurTc->ojdcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].BlsFixPerDurTc->ojdcurvesuffix,".blsfixperdurtc.jdcurve");
	      i++;
	      if(i < argc)
		c[cn].BlsFixPerDurTc->jdstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].BlsFixPerDurTc->usemask = 0;
	  c[cn].BlsFixPerDurTc->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].BlsFixPerDurTc->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].BlsFixPerDurTc->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}
	  

      /* -SoftenedTransit <"bls" | "blsfixper" | P0 T00 eta0 delta0 mconst0 cval0> fitephem fiteta fitcval fitdelta fitmconst correctlc omodel [modeloutdir] fit_harm [nharm nsubharm] */
      else if(!strncmp(argv[i],"-SoftenedTransit",16) && strlen(argv[i]) == 16)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_SOFTENEDTRANSIT;
	  if((c[cn].SoftenedTransit = (_SoftenedTransit *) malloc(sizeof(_SoftenedTransit))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)

	    {
	      if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
		{
		  c[cn].SoftenedTransit->frombls = 1;
		  c[cn].SoftenedTransit->fromblsfixper = 0;
		  c[cn].SoftenedTransit->cval0 = 100.;
		  m = -1;
		  /* Get the index for the last bls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_BLS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBLS);
		  else
		    c[cn].SoftenedTransit->lastblsindex = m;
		}
	      else if(!strncmp(argv[i],"blsfixper",9) && strlen(argv[i]) == 9)
		{
		  c[cn].SoftenedTransit->frombls = 0;
		  c[cn].SoftenedTransit->fromblsfixper = 1;
		  c[cn].SoftenedTransit->cval0 = 100.;
		  m = -1;
		  /* Get the index for the last blsfixper command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_FIXPERBLS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBLSFIXPER);
		  else
		    c[cn].SoftenedTransit->lastblsfixperindex = m;
		}
	      else
		{
		  c[cn].SoftenedTransit->frombls = 0;
		  c[cn].SoftenedTransit->fromblsfixper = 0;
		  c[cn].SoftenedTransit->period0 = atof(argv[i]);
		  i++;
		  if(i < argc)
		    c[cn].SoftenedTransit->T00 = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].SoftenedTransit->eta0 = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].SoftenedTransit->delta0 = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].SoftenedTransit->mconst0 = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].SoftenedTransit->cval0 = atof(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		}
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->fitephem = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->fiteta = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->fitcval = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->fitdelta = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->fitmconst = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].SoftenedTransit->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].SoftenedTransit->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].SoftenedTransit->modelsuffix,".softenedtransit.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].SoftenedTransit->dokillharm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].SoftenedTransit->dokillharm)
	    {
	      i++;
	      if(i < argc)
		{
		  if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		    {
		      c[cn].SoftenedTransit->pertype = PERTYPE_AOV;
		      m = -1;
		      /* Get the index for the last aov command */
		      for(l = 0; l < cn; l++)
			{
			  if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			    m = l;
			}
		      if(m < 0)
			vt_error(ERR_KILLHARM_NOAOV);
		      else
			c[cn].SoftenedTransit->lastaovindex = m;
		    }
		  else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		    {
		      c[cn].SoftenedTransit->pertype = PERTYPE_LS;
		      m = -1;
		      /* Get the index for the last aov command */
		      for(l = 0; l < cn; l++)
			{
			  if(c[l].cnum == CNUM_LS)
			    m = l;
			}
		      if(m < 0)
			vt_error(ERR_KILLHARM_NOLS);
		      else
			c[cn].SoftenedTransit->lastlsindex = m;
		    }
		  else if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
		    {
		      c[cn].SoftenedTransit->pertype = PERTYPE_BLS;
		      m = -1;
		      /* Get the index for the last aov command */
		      for(l = 0; l < cn; l++)
			{
			  if(c[l].cnum == CNUM_BLS)
			    m = l;
			}
		      if(m < 0)
			vt_error(ERR_KILLHARM_NOBLS);
		      else
			c[cn].SoftenedTransit->lastlsindex = m;
		    }
		  else if(!strcmp(argv[i],"fix"))
		    {
		      c[cn].SoftenedTransit->pertype = PERTYPE_FIX;
		      i++;
		      if(i < argc)
			c[cn].SoftenedTransit->per_harm = atof(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    }
		  else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		    {
		      c[cn].SoftenedTransit->pertype = PERTYPE_SPECIFIED;
		      k = 0;
		      i++;
		      if(i < argc) {
			if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			  i++;
			  if(i < argc)
			    k = atoi(argv[i]);
			  else
			    listcommands(argv[iterm],p);
			} else i--;
		      } else i--;
		      RegisterDataFromInputList(p,
						(void *) (&(c[cn].SoftenedTransit->per_harm_spec)),
						VARTOOLS_TYPE_DOUBLE,
						0, cn, 0, 0, NULL, k,
						"SOFTENEDTRANSIT_PERHARM");
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].SoftenedTransit->nharm = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].SoftenedTransit->nsubharm = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  cn++;
	} 

      /* -MandelAgolTransit <bls | blsfixper | P0 T00 r0 a0 <\"i\" inclination | \"b\" bimpact> e0 omega0 mconst0> <\"quad\" | \"nonlin\"> ldcoeff1_0 ... ldcoeffn_0 fitephem fitr fita fitinclterm fite fitomega fitmconst fitldcoeff1 ... fitldcoeffn fitRV [RVinputfile RVmodeloutfile K0 gamma0 fitK fitgamma] correctlc omodel [model_outdir] [\"modelvar\" var] [\"ophcurve\" model_outdir phmin phmax phstep] [\"ojdcurve\" model_outdir jdstep]*/
      else if(!strncmp(argv[i],"-MandelAgolTransit",18) && strlen(argv[i]) == 18)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_MANDELAGOLTRANSIT;
	  if((c[cn].MandelAgolTransit = (_MandelAgolTransit *) malloc(sizeof(_MandelAgolTransit))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, P0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, T00);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, r0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, a0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, inc0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, bimpact0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, sin_i0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, e0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, omega0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, mconst0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, K0);
	  VT_INIT_PARAM(c[cn].MandelAgolTransit, gamma0);
	  for(j=0;j<4;j++) {
	    c[cn].MandelAgolTransit->ldcoeffs0_source[j] = VARTOOLS_SOURCE_FIXED;
	    c[cn].MandelAgolTransit->ldcoeffs0_var[j] = NULL;
	    c[cn].MandelAgolTransit->ldcoeffs0_expr[j] = NULL;
	  }
	  c[cn].MandelAgolTransit->refititer = 1;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
		{
		  c[cn].MandelAgolTransit->frombls = 1;
		  c[cn].MandelAgolTransit->fromblsfixper = 0;
		  m = -1;
		  /* Get the index for the last bls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_BLS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBLS);
		  else
		    c[cn].MandelAgolTransit->lastblsindex = m;
		}
	      else if(!strncmp(argv[i],"blsfixper",9) && strlen(argv[i]) == 9)
		{
		  c[cn].MandelAgolTransit->frombls = 0;
		  c[cn].MandelAgolTransit->fromblsfixper = 1;
		  m = -1;
		  /* Get the index for the last blsfixper command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_FIXPERBLS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBLSFIXPER);
		  else
		    c[cn].MandelAgolTransit->lastblsfixperindex = m;
		}
	      else
		{
		  c[cn].MandelAgolTransit->frombls = 0;
		  c[cn].MandelAgolTransit->fromblsfixper = 0;
		  VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, P0, argv, i);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, T00, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, r0, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, a0, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    {
		      if(!strcmp(argv[i],"i"))
			{
			  i++;
			  if(i < argc) {
			    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, inc0, argv, i);
			    c[cn].MandelAgolTransit->inputinclterm = 0;
			  }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"b"))
			{
			  i++;
			  if(i < argc) {
			    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, bimpact0, argv, i);
			    c[cn].MandelAgolTransit->inputinclterm = 1;
			  }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, e0, argv, i);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, omega0, argv, i);
		    /* omega0 is stored in radians; convert fixed degree input */
		    if(c[cn].MandelAgolTransit->omega0_source == VARTOOLS_SOURCE_FIXED)
		      c[cn].MandelAgolTransit->omega0 *= M_PI/180.;
		  } else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, mconst0, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	    }
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"quad",4) && strlen(argv[i]) == 4)
		{
		  c[cn].MandelAgolTransit->type = 0;
		  c[cn].MandelAgolTransit->nldcoeff = 2;
		}
	      else if(!strncmp(argv[i],"nonlin",6) && strlen(argv[i]) == 6)
		{
		  c[cn].MandelAgolTransit->type = 1;
		  c[cn].MandelAgolTransit->nldcoeff = 4;
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  for(j=0;j<c[cn].MandelAgolTransit->nldcoeff;j++) {
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"var")) {
		c[cn].MandelAgolTransit->ldcoeffs0_source[j] = VARTOOLS_SOURCE_EXISTINGVARIABLE;
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MandelAgolTransit->ldcoeffs0_var[j]), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
	      } else if(!strcmp(argv[i],"expr")) {
		c[cn].MandelAgolTransit->ldcoeffs0_source[j] = VARTOOLS_SOURCE_EVALEXPRESSION;
		i++;
		if(i >= argc) listcommands(argv[iterm],p);
		parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MandelAgolTransit->ldcoeffs0_expr[j]));
	      } else {
		c[cn].MandelAgolTransit->ldcoeffs0_source[j] = VARTOOLS_SOURCE_FIXED;
		c[cn].MandelAgolTransit->ldcoeffs0[j] = atof(argv[i]);
	      }
	    } else
	      listcommands(argv[iterm],p);
	  }
	  if(c[cn].MandelAgolTransit->type != 1) {
	    c[cn].MandelAgolTransit->ldcoeffs0[2] = 0.;
	    c[cn].MandelAgolTransit->ldcoeffs0[3] = 0.;
	  }
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitephem = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitr = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fita = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitinclterm = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fite = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitomega = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitmconst = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitldcoeffs[0] = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitldcoeffs[1] = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].MandelAgolTransit->type == 1)
	    {
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->fitldcoeffs[2] = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->fitldcoeffs[3] = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    {
	      c[cn].MandelAgolTransit->fitldcoeffs[2] = 0;
	      c[cn].MandelAgolTransit->fitldcoeffs[3] = 0;
	    }
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->fitRV = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].MandelAgolTransit->fitRV)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].MandelAgolTransit->RVinputfile,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		sprintf(c[cn].MandelAgolTransit->RVmodeloutfile,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, K0, argv, i);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		VT_PARSE_DOUBLE(c[cn].MandelAgolTransit, gamma0, argv, i);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->fitK = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->fitgamma = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].MandelAgolTransit->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].MandelAgolTransit->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].MandelAgolTransit->modeloutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].MandelAgolTransit->modelsuffix,".mandelagoltransit.model");
	    }
	  c[cn].MandelAgolTransit->modelvarname = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"modelvar")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].MandelAgolTransit->modelvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].MandelAgolTransit->modelvarname,"%s",argv[i]);
	    } else
	      i--;
	  } else 
	    i--;
	  c[cn].MandelAgolTransit->ophcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ophcurve")) {
	      c[cn].MandelAgolTransit->ophcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].MandelAgolTransit->ophcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].MandelAgolTransit->ophcurvesuffix,".mandelagoltransit.phcurve");
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->phmin = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->phmax = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->phstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  c[cn].MandelAgolTransit->ojdcurve = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"ojdcurve")) {
	      c[cn].MandelAgolTransit->ojdcurve = 1;
	      i++;
	      if(i < argc)
		sprintf(c[cn].MandelAgolTransit->ojdcurveoutdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].MandelAgolTransit->ojdcurvesuffix,".mandelagoltransit.jdcurve");
	      i++;
	      if(i < argc)
		c[cn].MandelAgolTransit->jdstep = atof(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	  cn++;
	} 
      
      /*-microlens [\"f0\" [\"fix\" fixval | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"auto\"] [\"step\" initialstepsize] [\"novary\"]] [\"f1\" [\"fix\" fixval | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"auto\"] [\"step\" initialstepsize] [\"novary\"]] [\"u0\" [\"fix\" fixval | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"auto\"] [\"step\" initialstepsize] [\"novary\"]] [\"t0\" [\"fix\" fixval | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"auto\"] [\"step\" initialstepsize] [\"novary\"]] [\"tmax\" [\"fix\" fixval | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"auto\"] [\"step\" initialstepsize] [\"novary\"]] [\"step\" initialstepsize] [\"novary\"]] */
      else if(!strncmp(argv[i],"-microlens",10) && strlen(argv[i]) == 10)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_MICROLENS;
	  if((c[cn].MicroLens = (_MicroLens *) malloc(sizeof(_MicroLens))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  /* Set the initial values */
	  c[cn].MicroLens->f0_source = PERTYPE_AUTOFIND;
	  c[cn].MicroLens->f1_source = PERTYPE_AUTOFIND;
	  c[cn].MicroLens->u0_source = PERTYPE_AUTOFIND;
	  c[cn].MicroLens->t0_source = PERTYPE_AUTOFIND;
	  c[cn].MicroLens->tmax_source = PERTYPE_AUTOFIND;
	  c[cn].MicroLens->fitf0 = 1;
	  c[cn].MicroLens->fitf1 = 1;
	  c[cn].MicroLens->fitu0 = 1;
	  c[cn].MicroLens->fitt0 = 1;
	  c[cn].MicroLens->fittmax = 1;
	  c[cn].MicroLens->correctlc = 0;
	  c[cn].MicroLens->omodel = 0;
	  c[cn].MicroLens->f0_initialstep = 0;
	  c[cn].MicroLens->f1_initialstep = 0;
	  c[cn].MicroLens->u0_initialstep = 0;
	  c[cn].MicroLens->t0_initialstep = 0;
	  c[cn].MicroLens->tmax_initialstep = 0;
	  /* Check for options */
	  /* do f0 */
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"f0",2) && strlen(argv[i]) == 2)
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f0_source = PERTYPE_FIX;
			      c[cn].MicroLens->f00_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].MicroLens->f0_source = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MicroLens->f00_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].MicroLens->f0_source = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MicroLens->f00_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->f0_source = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].MicroLens->f00)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "MICROLENS_F0");
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f0_source = PERTYPE_FIXCOLUMN;
			      increaselinkedcols(p, &(c[cn].MicroLens->f0_linkedcolumn), argv[i], cn);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"auto",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->f0_source = PERTYPE_AUTOFIND;
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"step",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f0_initialstep = 1;
			      c[cn].MicroLens->f0_initialstepval = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"novary",6) && strlen(argv[i]) == 6)
			{
			  c[cn].MicroLens->fitf0 = 0;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  /* do f1 */
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"f1",2) && strlen(argv[i]) == 2)
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f1_source = PERTYPE_FIX;
			      c[cn].MicroLens->f10_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].MicroLens->f1_source = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MicroLens->f10_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].MicroLens->f1_source = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MicroLens->f10_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->f1_source = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].MicroLens->f10)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "MICROLENS_F1");
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f1_source = PERTYPE_FIXCOLUMN;
			      increaselinkedcols(p, &(c[cn].MicroLens->f1_linkedcolumn), argv[i], cn);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"auto",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->f1_source = PERTYPE_AUTOFIND;
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"step",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->f1_initialstep = 1;
			      c[cn].MicroLens->f1_initialstepval = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"novary",6) && strlen(argv[i]) == 6)
			{
			  c[cn].MicroLens->fitf1 = 0;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  /* do u0 */
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"u0",2) && strlen(argv[i]) == 2)
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->u0_source = PERTYPE_FIX;
			      c[cn].MicroLens->u00_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].MicroLens->u0_source = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MicroLens->u00_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].MicroLens->u0_source = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MicroLens->u00_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->u0_source = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].MicroLens->u00)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "MICROLENS_U0");
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->u0_source = PERTYPE_FIXCOLUMN;
			      increaselinkedcols(p, &(c[cn].MicroLens->u0_linkedcolumn), argv[i], cn);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"auto",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->u0_source = PERTYPE_AUTOFIND;
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"step",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->u0_initialstep = 1;
			      c[cn].MicroLens->u0_initialstepval = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"novary",6) && strlen(argv[i]) == 6)
			{
			  c[cn].MicroLens->fitu0 = 0;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  /* do t0 */
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"t0",2) && strlen(argv[i]) == 2)
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->t0_source = PERTYPE_FIX;
			      c[cn].MicroLens->t00_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].MicroLens->t0_source = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MicroLens->t00_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].MicroLens->t0_source = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MicroLens->t00_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->t0_source = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].MicroLens->t00)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "MICROLENS_T0");
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->t0_source = PERTYPE_FIXCOLUMN;
			      increaselinkedcols(p, &(c[cn].MicroLens->t0_linkedcolumn), argv[i], cn);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"auto",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->t0_source = PERTYPE_AUTOFIND;
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"step",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->t0_initialstep = 1;
			      c[cn].MicroLens->t0_initialstepval = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"novary",6) && strlen(argv[i]) == 6)
			{
			  c[cn].MicroLens->fitt0 = 0;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  /* do tmax */
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"tmax",4) && strlen(argv[i]) == 4)
		{
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->tmax_source = PERTYPE_FIX;
			      c[cn].MicroLens->tmax0_fix = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].MicroLens->tmax_source = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MicroLens->tmax0_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].MicroLens->tmax_source = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].MicroLens->tmax0_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->tmax_source = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].MicroLens->tmax0)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "MICROLENS_TMAX");
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->tmax_source = PERTYPE_FIXCOLUMN;
			      increaselinkedcols(p, &(c[cn].MicroLens->tmax_linkedcolumn), argv[i], cn);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"auto",4) && strlen(argv[i]) == 4)
			{
			  c[cn].MicroLens->tmax_source = PERTYPE_AUTOFIND;
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"step",4) && strlen(argv[i]) == 4)
			{
			  i++;
			  if(i < argc)
			    {
			      c[cn].MicroLens->tmax_initialstep = 1;
			      c[cn].MicroLens->tmax_initialstepval = atof(argv[i]);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			i--;
		    }
		  else
		    i--;
		  i++;
		  if(i < argc)
		    {
		      if(!strncmp(argv[i],"novary",6) && strlen(argv[i]) == 6)
			{
			  c[cn].MicroLens->fittmax = 0;
			}
		      else
			i--;
		    }
		  else
		    i--;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"correctlc",9) && strlen(argv[i]) == 9)
		{
		  c[cn].MicroLens->correctlc = 1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"omodel",6) && strlen(argv[i]) == 6)
		{
		  i++;
		  if(i < argc)
		    {
		      c[cn].MicroLens->omodel = 1;
		      sprintf(c[cn].MicroLens->modeloutdir,"%s",argv[i]);
		      sprintf(c[cn].MicroLens->modelsuffix,".microlens");
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  cn++;
	}

      /* -SYSREM Ninput_color [\"column\" col1] Ninput_airmass initial_airmass_file sigma_clip1 sigma_clip2 saturation correctlc omodel [model_outdir] otrends [trend_outfile] useweights */
      else if(!strncmp(argv[i],"-SYSREM",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  p->readallflag = 1;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_SYSREM;
	  if((c[cn].Sysrem = (_Sysrem *) malloc(sizeof(_Sysrem))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->Nsysrem_color = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  k = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
	      i++;
	      if(i < argc)
		k = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  if(c[cn].Sysrem->Nsysrem_color > 0) {
	    RegisterDataFromInputList(p,
				      (void *)(&(c[cn].Sysrem->initial_colors_readin)),
				      VARTOOLS_TYPE_DOUBLE,
				      c[cn].Sysrem->Nsysrem_color,
				      cn, 0, 0, NULL, k,
				      "SYSREM_INITIAL_COLOR_TERM");
	  }
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->Nsysrem_airmass = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Sysrem->Nsysrem_total = c[cn].Sysrem->Nsysrem_color + c[cn].Sysrem->Nsysrem_airmass;
	  if(c[cn].Sysrem->Nsysrem_color < 0 || c[cn].Sysrem->Nsysrem_airmass < 0)
	    listcommands(argv[iterm],p);
	  if(c[cn].Sysrem->Nsysrem_total <= 0)
	    listcommands(argv[iterm],p);
	  if((c[cn].Sysrem->final_colors = (double **) malloc(c[cn].Sysrem->Nsysrem_total * sizeof(double *))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    sprintf(c[cn].Sysrem->dates_name,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->sigma_clip1 = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->sigma_clip2 = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->saturation = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Sysrem->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Sysrem->model_outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].Sysrem->model_suffix,".sysrem.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->otrend = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Sysrem->otrend)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].Sysrem->trends_outname,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	    }
	  i++;
	  if(i < argc)
	    c[cn].Sysrem->useweights = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Sysrem->useweights < 0 || c[cn].Sysrem->useweights > 2)
	    vt_error(ERR_SYSREMUSEWEIGHTS);
	  cn++;
	}

      /* -TFA trendlist [\"readformat\" Nskip jdcol magcol] [\"trend_coeff_priors\" trend_coeff_prior_file [\"use_lc_errors\" | \"weight_by_template_stddev\"]] dates_file pixelsep [\"xycol\" xcol ycol] correctlc ocoeff [coeff_outdir] omodel [model_outdir] [\"clip\" sigclipfactor [\"usemedian\"] [\"useMAD\"]] [\"fitmask\" maskvar] [\"outfitmask\" outmaskvar]*/
      else if(!strncmp(argv[i],"-TFA",4) && strlen(argv[i]) == 4)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_TFA;
	  if((c[cn].TFA = (_TFA *) malloc(sizeof(_TFA))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    sprintf(c[cn].TFA->trend_list_name,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  c[cn].TFA->Nskip_trend = 0;
	  c[cn].TFA->JDcol_trend = 1;
	  c[cn].TFA->magcol_trend = 2;
	  c[cn].TFA->jdcol_isfromheader = 0;
	  c[cn].TFA->magcol_isfromheader = 0;
	  c[cn].TFA->use_trend_coeff_priors = 0;
	  c[cn].TFA->use_lc_errors = 0;
	  c[cn].TFA->weight_by_template_stddev = 0;
	  c[cn].TFA->clipping = VARTOOLS_TFA_DEFAULT_CLIPPING_VALUE;
	  c[cn].TFA->clippingusemedian = 0;
	  c[cn].TFA->clippinguseMAD = 0;
	  c[cn].TFA->usefitmask = 0;
	  c[cn].TFA->fitmaskvarname = NULL;
	  c[cn].TFA->fitmaskvar = NULL;
	  c[cn].TFA->outputfitmask = 0;
	  c[cn].TFA->outputfitmaskvarname = NULL;
	  c[cn].TFA->outputfitmaskvar = NULL;
	  c[cn].TFA->do_refmag = 0;
	  c[cn].TFA->refmag_usemedian = 0;
	  VT_INIT_PARAM(c[cn].TFA, refmag);
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"readformat",10) && strlen(argv[i]) == 10)
		{
		  i++;
		  if(i < argc)
		    c[cn].TFA->Nskip_trend = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    if(isstringint(argv[i])) {
		      c[cn].TFA->JDcol_trend = atoi(argv[i]);
		    } else {
		      sprintf(c[cn].TFA->jdcol_headername,"%s",argv[i]);
		      c[cn].TFA->jdcol_isfromheader = 1;
		    }
		  }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    if(isstringint(argv[i])) {
		      c[cn].TFA->magcol_trend = atoi(argv[i]);
		    } else {
		      sprintf(c[cn].TFA->magcol_headername,"%s",argv[i]);
		      c[cn].TFA->magcol_isfromheader = 1;
		    }
		  } else
		    listcommands(argv[iterm],p);
		  i++;
		}
	    }

	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"trend_coeff_priors"))
		{
		  c[cn].TFA->use_trend_coeff_priors = 1;
		  i++;
		  if(i < argc)
		    sprintf(c[cn].TFA->trend_prior_list_name,"%s",argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    if(!strcmp(argv[i],"use_lc_errors")) {
		      c[cn].TFA->use_lc_errors = 1;
		      i++;
		    }
		    else if(!strcmp(argv[i],"weight_by_template_stddev")) {
		      c[cn].TFA->weight_by_template_stddev = 1;
		      i++;
		    }
		  }
		} 
	    }

	  if(i < argc)
	    sprintf(c[cn].TFA->dates_name,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].TFA->pixelsep = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  k = 0;
	  l = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"xycol",5) && strlen(argv[i]) == 5) {
	      i++;
	      if(i < argc)
		k = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		l = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].TFA->lcx)),
				    VARTOOLS_TYPE_DOUBLE,
				    1, cn, 0, 0, NULL, k, 
				    "TFA_STAR_X_POS");
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].TFA->lcy)),
				    VARTOOLS_TYPE_DOUBLE,
				    1, cn, 0, 0, NULL, l, 
				    "TFA_STAR_Y_POS");
	  i++;
	  if(i < argc)
	    c[cn].TFA->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].TFA->ocoeff = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].TFA->ocoeff)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].TFA->coeff_outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].TFA->coeff_suffix,".tfa.coeff");
	    }
	  i++;
	  if(i < argc)
	    c[cn].TFA->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].TFA->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].TFA->model_outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].TFA->model_suffix,".tfa.model");
	    }


	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"clip")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      c[cn].TFA->clipping = atof(argv[i]);

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"usemedian")) {
		  c[cn].TFA->clippingusemedian = 1;
		}
		else
		  i--;
	      } else
		i--;

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"useMAD")) {
		  c[cn].TFA->clippinguseMAD = 1;
		}
		else
		  i--;
	      } else
		i--;
	    }
	    else
	      i--;
	  } else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fitmask")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].TFA->fitmaskvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].TFA->fitmaskvarname,"%s",argv[i]);
	      c[cn].TFA->usefitmask = 1;
	    } else
	      i--;
	  }
	  else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"outfitmask")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].TFA->outputfitmaskvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].TFA->outputfitmaskvarname,"%s",argv[i]);
	      c[cn].TFA->outputfitmask = 1;
	    } else
	      i--;
	  }
	  else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"refmag")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      c[cn].TFA->do_refmag = 1;
	      if(!c[cn].TFA->correctlc) {
		fprintf(stderr, "-TFA: 'refmag' requires correctlc to be enabled; the corrected light curve must be written for its level to be reset\n");
		listcommands(argv[iterm],p);
	      }
	      VT_PARSE_DOUBLE(c[cn].TFA, refmag, argv, i);
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"usemedian")) {
		  c[cn].TFA->refmag_usemedian = 1;
		} else
		  i--;
	      } else
		i--;
	    } else
	      i--;
	  }
	  else
	    i--;

	  cn++;
	}

      /* -TFA_SR trendlist [\"readformat\" Nskip jdcol magcol] dates_file [\"decorr\" iterativeflag Nlcterms lccolumn1 lcorder1 ...] pixelsep [\"xycol\" colx coly] correctlc ocoeff [coeff_outdir] omodel [model_outdir] dotfafirst tfathresh maxiter <\"bin\" nbins [\"period\" <\"aov\" | \"ls\" | \"bls\" | \"list\" | \"fix\" period>] | \"signal\" filename | \"harm\" Nharm Nsubharm [\"period\" <\"aov\" | \"ls\" | \"bls\" | \"list\" | \"fix\" period>]> [\"clip\" sigclipfactor [\"usemedian\"] [\"useMAD\"]] [\"fitmask\" maskvar] [\"outfitmask\" outmaskvar]*/
      else if(!strncmp(argv[i],"-TFA_SR",7) && strlen(argv[i]) == 7)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_TFA_SR;
	  if((c[cn].TFA_SR = (_TFA_SR *) malloc(sizeof(_TFA_SR))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    sprintf(c[cn].TFA_SR->trend_list_name,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  c[cn].TFA_SR->Nskip_trend = 0;
	  c[cn].TFA_SR->JDcol_trend = 1;
	  c[cn].TFA_SR->magcol_trend = 2;
	  c[cn].TFA_SR->jdcol_isfromheader = 0;
	  c[cn].TFA_SR->magcol_isfromheader = 0;
	  c[cn].TFA_SR->clipping = VARTOOLS_TFA_DEFAULT_CLIPPING_VALUE;
	  c[cn].TFA_SR->clippingusemedian = 0;
	  c[cn].TFA_SR->clippinguseMAD = 0;
	  c[cn].TFA_SR->usefitmask = 0;
	  c[cn].TFA_SR->fitmaskvarname = NULL;
	  c[cn].TFA_SR->fitmaskvar = NULL;
	  c[cn].TFA_SR->outputfitmask = 0;
	  c[cn].TFA_SR->outputfitmaskvarname = NULL;
	  c[cn].TFA_SR->outputfitmaskvar = NULL;
	  c[cn].TFA_SR->do_refmag = 0;
	  c[cn].TFA_SR->refmag_usemedian = 0;
	  VT_INIT_PARAM(c[cn].TFA_SR, refmag);

	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"readformat",10) && strlen(argv[i]) == 10)
		{
		  i++;
		  if(i < argc)
		    c[cn].TFA_SR->Nskip_trend = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    if(isstringint(argv[i])) {
		      c[cn].TFA_SR->JDcol_trend = atoi(argv[i]);
		    } else {
		      sprintf(c[cn].TFA_SR->jdcol_headername,"%s",argv[i]);
		      c[cn].TFA_SR->jdcol_isfromheader = 1;
		    }
		  }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc) {
		    if(isstringint(argv[i])) {
		      c[cn].TFA_SR->magcol_trend = atoi(argv[i]);
		    } else {
		      sprintf(c[cn].TFA_SR->magcol_headername,"%s",argv[i]);
		      c[cn].TFA_SR->magcol_isfromheader = 1;
		    }
		  }
		  else
		    listcommands(argv[iterm],p);
		  i++;
		}
	    }
	  if(i < argc)
	    sprintf(c[cn].TFA_SR->dates_name,"%s",argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].TFA_SR->decorrflag = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"decorr",6) && strlen(argv[i]) == 6)
		{
		  c[cn].TFA_SR->decorrflag = 1;
		  i++;
		  if(i < argc)
		    c[cn].TFA_SR->decorr_iterate = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  i++;
		  if(i < argc)
		    c[cn].TFA_SR->decorr_Nlcterms = atoi(argv[i]);
		  else
		    listcommands(argv[iterm],p);
		  if(c[cn].TFA_SR->decorr_Nlcterms > 0) {
		    if((c[cn].TFA_SR->lcdecorr_terms_in = (double ***) malloc(c[cn].TFA_SR->decorr_Nlcterms * sizeof(double **))) == NULL ||
		       (c[cn].TFA_SR->decorr_lc_order = (int *) malloc(c[cn].TFA_SR->decorr_Nlcterms * sizeof(int))) == NULL ||
		       (c[cn].TFA_SR->decorr_lc_columns = (int *) malloc(c[cn].TFA_SR->decorr_Nlcterms * sizeof(int))) == NULL)
		      vt_error(ERR_MEMALLOC);
		  }
		  for(j=0;j<c[cn].TFA_SR->decorr_Nlcterms;j++)
		    {
		      i++;
		      if(i < argc)
			c[cn].TFA_SR->decorr_lc_columns[j] = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		      i++;
		      if(i < argc)
			c[cn].TFA_SR->decorr_lc_order[j] = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		      if(c[cn].TFA_SR->decorr_lc_order[j] <= 0)
			vt_error(ERR_WRONGORDER);
		    }
		  i++;
		}
	    }
	  if(i < argc)
	    c[cn].TFA_SR->pixelsep = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  k = 0;
	  l = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"xycol",5) && strlen(argv[i]) == 5) {
	      i++;
	      if(i < argc)
		k = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc)
		l = atoi(argv[i]);
	      else
		listcommands(argv[iterm],p);
	    } else i--;
	  } else i--;
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].TFA_SR->lcx)),
				    VARTOOLS_TYPE_DOUBLE,
				    1, cn, 0, 0, NULL, k, 
				    "TFA_SR_STAR_X_POS");
	  RegisterDataFromInputList(p,
				    (void *) (&(c[cn].TFA_SR->lcy)),
				    VARTOOLS_TYPE_DOUBLE,
				    1, cn, 0, 0, NULL, l, 
				    "TFA_SR_STAR_Y_POS");
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->correctlc = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->ocoeff = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].TFA_SR->ocoeff)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].TFA_SR->coeff_outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].TFA_SR->coeff_suffix,".tfa.coeff");
	    }
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->omodel = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].TFA_SR->omodel)
	    {
	      i++;
	      if(i < argc)
		sprintf(c[cn].TFA_SR->model_outdir,"%s",argv[i]);
	      else
		listcommands(argv[iterm],p);
	      sprintf(c[cn].TFA_SR->model_suffix,".tfa.model");
	    }
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->dotfafirst = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->tfathresh = atof(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    c[cn].TFA_SR->maxiter = atoi(argv[i]);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].TFA_SR->use_bin = 0;
	  c[cn].TFA_SR->use_period = 0;
	  c[cn].TFA_SR->use_harm = 0;
	  i++;
	  if(i < argc) {
	    if(!strncmp(argv[i],"bin",3) && strlen(argv[i]) == 3)
	      {
		c[cn].TFA_SR->use_bin = 1;
		i++;
		if(i < argc)
		  c[cn].TFA_SR->nbins = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"period",6) && strlen(argv[i]) == 6)
		    {
		      c[cn].TFA_SR->use_period = 1;
		      i++;
		      if(i < argc)
			{
			  if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_AOV;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOAOV);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_LS;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_LS)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOLS);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_BLS;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_BLS)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOBLS);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_SPECIFIED;
			      k = 0;
			      i++;
			      if(i < argc) {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				} else i--;
			      } else i--;
			      RegisterDataFromInputList(p,
							(void *) (&(c[cn].TFA_SR->periods)),
							VARTOOLS_TYPE_DOUBLE,
							1, cn, 0, 0, NULL, k,
							"TFA_SR_PERIOD");
			    }
			  else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_FIX;
			      i++;
			      if(i < argc)
				c[cn].TFA_SR->fixperiod = atof(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    i--;
		}
		else
		  i--;
	      }
	    else if(!strncmp(argv[i],"signal",6) && strlen(argv[i]) == 6)
	      {
		i++;
		if(i < argc)
		  {
		    sprintf(c[cn].TFA_SR->signal_listname,"%s",argv[i]);
		  }
		else
		  listcommands(argv[iterm],p);
	      }
	    else if(!strncmp(argv[i],"harm",4) && strlen(argv[i]) == 4)
	      {
		c[cn].TFA_SR->use_harm = 1;
		i++;
		if(i < argc)
		  c[cn].TFA_SR->Nharm = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
		i++;
		if(i < argc)
		  c[cn].TFA_SR->Nsubharm = atoi(argv[i]);
		else
		  listcommands(argv[iterm],p);
		i++;
		if(i < argc) {
		  if(!strncmp(argv[i],"period",6) && strlen(argv[i]) == 6)
		    {
		      c[cn].TFA_SR->use_period = 1;
		      i++;
		      if(i < argc)
			{
			  if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_AOV;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOAOV);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_LS;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_LS)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOLS);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_BLS;
			      m = -1;
			      /* Get the index for the last aov command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_BLS)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOBLS);
			      else
				c[cn].TFA_SR->lastindex = m;
			    }
			  else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_SPECIFIED;
			      k = 0;
			      i++;
			      if(i < argc) {
				if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
				  i++;
				  if(i < argc)
				    k = atoi(argv[i]);
				  else
				    listcommands(argv[iterm],p);
				} else i--;
			      } else i--;
			      RegisterDataFromInputList(p,
							(void *) (&(c[cn].TFA_SR->periods)),
							VARTOOLS_TYPE_DOUBLE,
							1, cn, 0, 0, NULL, k,
							"TFA_SR_PERIOD");
			    }
			  else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			    {
			      c[cn].TFA_SR->pertype = PERTYPE_FIX;
			      i++;
			      if(i < argc)
				c[cn].TFA_SR->fixperiod = atof(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    }
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		  else
		    i--;
		}
		else
		  i--;
	      }
	  }
	  else
	    listcommands(argv[iterm],p);

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"clip")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      c[cn].TFA_SR->clipping = atof(argv[i]);

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"usemedian")) {
		  c[cn].TFA_SR->clippingusemedian = 1;
		}
		else
		  i--;
	      } else
		i--;

	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"useMAD")) {
		  c[cn].TFA_SR->clippinguseMAD = 1;
		}
		else
		  i--;
	      } else
		i--;
	    }
	    else
	      i--;
	  } else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"fitmask")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].TFA_SR->fitmaskvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].TFA_SR->fitmaskvarname,"%s",argv[i]);
	      c[cn].TFA_SR->usefitmask = 1;
	    } else
	      i--;
	  }
	  else
	    i--;
	    
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"outfitmask")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].TFA_SR->outputfitmaskvarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].TFA_SR->outputfitmaskvarname,"%s",argv[i]);
	      c[cn].TFA_SR->outputfitmask = 1;
	    } else
	      i--;
	  }
	  else
	    i--;

	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"refmag")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      c[cn].TFA_SR->do_refmag = 1;
	      if(!c[cn].TFA_SR->correctlc) {
		fprintf(stderr, "-TFA_SR: 'refmag' requires correctlc to be enabled; the corrected light curve must be written for its level to be reset\n");
		listcommands(argv[iterm],p);
	      }
	      VT_PARSE_DOUBLE(c[cn].TFA_SR, refmag, argv, i);
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"usemedian")) {
		  c[cn].TFA_SR->refmag_usemedian = 1;
		} else
		  i--;
	      } else
		i--;
	    } else
	      i--;
	  }
	  else
	    i--;

	  cn++;
	}

      /* -binlc combinetype <\"binsize\" binsize | \"nbins\" nbins> [\"bincolumns\" var1[:stats1][,var2[:stats2],...]] [\"T0\" <\"fix\" T0 | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> | \"expr\" expression>] [\"firstbinshift\" firstbinshift] <\"tcenter\" | \"taverage\" | \"tmedian\" | \"tnoshrink\" \"bincolumnsonly\"> ["maskpoints" maskvar]*/
      else if(!strncmp(argv[i],"-binlc",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_BINLC;
	  if((c[cn].Binlc = (_Binlc *) malloc(sizeof(_Binlc))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Binlc->only_bin_columns = 0;
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"average")) {
		c[cn].Binlc->medflag = VARTOOLS_BINLC_BINTYPE_AVERAGE;
	      }
	      else if(!strcmp(argv[i],"median")) {
		c[cn].Binlc->medflag = VARTOOLS_BINLC_BINTYPE_MEDIAN;
	      }
	      else if(!strcmp(argv[i],"weightedaverage")) {
		c[cn].Binlc->medflag = VARTOOLS_BINLC_BINTYPE_WEIGHTEDAVERAGE;
	      }
	      else
		c[cn].Binlc->medflag = atoi(argv[i]);
	    }
	  else
	    listcommands(argv[iterm],p);
	  if(c[cn].Binlc->medflag < VARTOOLS_BINLC_BINTYPE_AVERAGE || c[cn].Binlc->medflag > VARTOOLS_BINLC_BINTYPE_WEIGHTEDAVERAGE)
	    listcommands(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"binsize",7) && strlen(argv[i]) == 7)
		{
		  c[cn].Binlc->binsize_Nbins_flag = 0;
		  i++;
		  if(i < argc)
		    VT_PARSE_DOUBLE(c[cn].Binlc, binsize, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"nbins",5) && strlen(argv[i]) == 5)
		{
		  c[cn].Binlc->binsize_Nbins_flag = 1;
		  i++;
		  if(i < argc)
		    VT_PARSE_INT(c[cn].Binlc, Nbins, argv, i);
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Binlc->binvarstring = NULL;
	  c[cn].Binlc->Nvar = 0;
	  c[cn].Binlc->t0exprstring = NULL;  /* so FreeCommands can free on non-NULL */
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strcmp(argv[i],"bincolumns")) {
	    i++;
	    if(i >= argc)
	      listcommands(argv[iterm],p);
	    if((c[cn].Binlc->binvarstring = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
	      vt_error(ERR_MEMALLOC);
	    sprintf(c[cn].Binlc->binvarstring,"%s",argv[i]);
	    if(binlc_parsevarstring(c[cn].Binlc))
	      listcommands(argv[iterm],p);
	  } else 
	    i--;

	  c[cn].Binlc->T0source = -1;
	  i++;
	  if(i >= argc)
	    i--;
	  else {
	    if(!strcmp(argv[i],"T0")) {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      if(!strcmp(argv[i],"fix"))
		{
		  c[cn].Binlc->T0source = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].Binlc->t0fixval = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"var"))
		{
		  c[cn].Binlc->T0source = PERTYPE_VAR;
		  i++;
		  if(i < argc)
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Binlc->t0fixval_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"fixcolumn"))
		{
		  c[cn].Binlc->T0source = PERTYPE_FIXCOLUMN;
		  i++;
		  if(i < argc)
		    increaselinkedcols(p, &(c[cn].Binlc->t0_linkedcolumn), argv[i], cn);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"list"))
		{
		  c[cn].Binlc->T0source = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strcmp(argv[i],"column")) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].Binlc->t0listval)),
					    VARTOOLS_TYPE_DOUBLE,
					    0, cn, 0, 0, NULL, k,
					    "BINLC_T0");
		}
	      else if(!strcmp(argv[i],"expr"))
		{
		  c[cn].Binlc->T0source = PERTYPE_EXPR;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
/*		  if((c[cn].Binlc->t0expr = (_Expression *) malloc(sizeof(_Expression))) == NULL)
		    error(ERR_MEMALLOC);*/
		  if((c[cn].Binlc->t0exprstring = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
		    vt_error(ERR_MEMALLOC);
		  sprintf(c[cn].Binlc->t0exprstring,"%s",argv[i]);
		}
	    }
	    else
	      i--;
	  }

	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(!strncmp(argv[i],"binshift",8) && strlen(argv[i]) == 8)
	    {
	      /* New (multiplicative) shift: t0 -= firstbin * binsize. */
	      c[cn].Binlc->firstbinflag = 1;
	      c[cn].Binlc->binshift_mult = 1;
	      i++;
	      if(i < argc)
		VT_PARSE_DOUBLE(c[cn].Binlc, firstbin, argv, i);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	    }
	  else if(!strncmp(argv[i],"firstbinshift",13) && strlen(argv[i]) == 13)
	    {
	      /* Legacy (divisive) shift: t0 -= firstbin / binsize.  Retained
		 for backward compatibility; users should prefer "binshift". */
	      c[cn].Binlc->firstbinflag = 1;
	      c[cn].Binlc->binshift_mult = 0;
	      i++;
	      if(i < argc)
		VT_PARSE_DOUBLE(c[cn].Binlc, firstbin, argv, i);
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	    }
	  else {
	    c[cn].Binlc->firstbinflag = 0;
	    c[cn].Binlc->binshift_mult = 0;
	  }
	  if(!strcmp(argv[i],"tcenter"))
	    c[cn].Binlc->tflag = VARTOOLS_BINLC_TIMETYPE_CENTER;
	  else if(!strcmp(argv[i],"taverage"))
	    c[cn].Binlc->tflag = VARTOOLS_BINLC_TIMETYPE_AVERAGE;
	  else if(!strcmp(argv[i],"tmedian"))
	    c[cn].Binlc->tflag = VARTOOLS_BINLC_TIMETYPE_MEDIAN;
	  else if(!strcmp(argv[i],"tnoshrink")) {
	    c[cn].Binlc->tflag = VARTOOLS_BINLC_TIMETYPE_NOSHRINK;
	    i++;
	    if(i < argc) {
	      if(!strcmp(argv[i],"bincolumnsonly")) {
		c[cn].Binlc->only_bin_columns = 1;
	      } else
		i--;
	    } else
	      i--;
	  }
	  else {
	    c[cn].Binlc->tflag = atoi(argv[i]);
	    if(c[cn].Binlc->tflag == VARTOOLS_BINLC_TIMETYPE_NOSHRINK) {
	      i++;
	      if(i < argc) {
		if(!strcmp(argv[i],"bincolumnsonly")) {
		  c[cn].Binlc->only_bin_columns = 1;
		} else
		  i--;
	      } else
		i--;
	    }
	  }
	  if(c[cn].Binlc->tflag < VARTOOLS_BINLC_TIMETYPE_CENTER || 
	     c[cn].Binlc->tflag > VARTOOLS_BINLC_TIMETYPE_NOSHRINK)
	    listcommands(argv[iterm],p);
	  c[cn].Binlc->usemask = 0;
	  c[cn].Binlc->maskvar = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"maskpoints")) {
	      c[cn].Binlc->usemask = 1;
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Binlc->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
	    } else
	      i--;
	  } else 
	    i--;
	  cn++;
	}
	    
      /* -match [\"file\" filename | \"inlist\" inlistcolumn] [\"opencommand\" command] [\"skipnum\" Nskip] [\"skipchar\" <skipchar1[,skipchar2,...]>] [\"delimiter\" delimiter] <\"matchcolumn\" [varname:colnum | colnum]> <\"addcolumns\" varname1:colnum1[:coltype1[:colformat1]][,varname2:colnum2[:coltype2[:colformat2]],...]> <\"cullmissing\" | \"nanmissing\" | \"missingval\" value> */
      else if(!strcmp(argv[i],"-match"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_MATCHCOMMAND;
	  if((c[cn].MatchCommand = (_MatchCommand *) malloc(sizeof(_MatchCommand))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParseMatchCommand(&i, argc, argv, p, c[cn].MatchCommand, cn))
	    listcommands(argv[iterm],p);
	  cn++;
	}
	    
      /* -medianfilter time [\"average\" | \"weightedaverage\"] */
      else if(!strncmp(argv[i],"-medianfilter",13) && strlen(argv[i]) == 13)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].require_sort = 1;
	  c[cn].cnum = CNUM_MEDIANFILTER;
	  if((c[cn].MedianFilter = (_MedianFilter *) malloc(sizeof(_MedianFilter))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  i++;
	  if(i < argc)
	    VT_PARSE_DOUBLE(c[cn].MedianFilter, time, argv, i);
	  else
	    listcommands(argv[iterm],p);
	  c[cn].MedianFilter->usemean=0;
	  c[cn].MedianFilter->replace=0;
	  c[cn].MedianFilter->usemask=0;
	  c[cn].MedianFilter->maskvar=NULL;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"average",7) && strlen(argv[i]) == 7)
		{
		  c[cn].MedianFilter->usemean=1;
		}
	      else if(!strncmp(argv[i],"weightedaverage",15) && strlen(argv[i]) == 15)
		{
		  c[cn].MedianFilter->usemean=2;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"replace",7) && strlen(argv[i]) == 7)
		{
		  c[cn].MedianFilter->replace=1;
		}
	      else
		i--;
	    }
	  else
	    i--;
	  /* ["maskpoints" maskvar] */
	  i++;
	  if(i < argc)
	    {
	      if(!strcmp(argv[i],"maskpoints"))
		{
		  c[cn].MedianFilter->usemask=1;
		  i++;
		  if(i >= argc)
		    listcommands(argv[iterm],p);
		  parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].MedianFilter->maskvar), VARTOOLS_VECTORTYPE_LC, VARTOOLS_TYPE_NUMERIC);
		}
	      else
		i--;
	    }
	  else
	    i--;
	  cn++;
	}
	    
      /* -sortlc [\"var\" varname] [\"reverse\"] */
      else if(!strcmp(argv[i],"-sortlc"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_SORTLC;
	  if((c[cn].SortLC = (_SortLC *) malloc(sizeof(_SortLC))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].SortLC->issortvar = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"var")) {
	      i++;
	      if(i >= argc)
		listcommands(argv[iterm],p);
	      c[cn].SortLC->issortvar = 1;
	      if((c[cn].SortLC->sortvarname = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].SortLC->sortvarname,"%s",argv[i]);
	    } else
	      i--;
	  } else
	    i--;
	  c[cn].SortLC->isreverse = 0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"reverse")) {
	      c[cn].SortLC->isreverse = 1;
	    } else
	      i--;
	  } else
	    i--;

	  cn++;
	}

      /* -wwz <\"maxfreq\" <\"auto\" | maxfreq>> <\"freqsamp\" freqsamp> <\"tau0\" <\"auto\" | tau0>> <\"tau1\" <\"auto\" | tau1>> <\"dtau\" <\"auto\" | dtau>> [\"c\" cval] [\"outfulltransform\" outdir [\"fits\"] [\"format\" format]] [\"outmaxtransform\" outdir [\"format\" format]] [\"maskpoints\" maskvar] */
      else if(!strcmp(argv[i],"-wwz"))
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_WWZ;
	  if((c[cn].WWZ = (_WWZ *) malloc(sizeof(_WWZ))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  if(ParseWWZCommand(&i, argc, argv, p, c[cn].WWZ, &(c[cn])))
	    listcommands(argv[iterm],p);
	  cn++;
	}

      /* -Phase <"aov" | "ls" | "bls" | "fixcolumn" <colname | colnum> | "list" ["column" col] | "fix" P> ["T0" <"bls" phaseTc | "fixcolumn" <colname | colnum> | "list" ["column" col] | "fix" T0>] ["phasevar" var] ["startphase" value]*/
      else if((!strncmp(argv[i],"-Phase",6) || !strncmp(argv[i],"-phase",6)) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_PHASE;
	  if((c[cn].Phase = (_Phase *) malloc(sizeof(_Phase))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  c[cn].Phase->t0type = PERTYPE_AUTOFIND;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"aov",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Phase->pertype = PERTYPE_AOV;
		  m = -1;
		  /* Get the index for the last aov command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_AOV || c[l].cnum == CNUM_HARMAOV)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOAOV);
		  else
		    c[cn].Phase->lastaovindex = m;
		}
	      else if(!strncmp(argv[i],"ls",2) && strlen(argv[i]) == 2)
		{
		  c[cn].Phase->pertype = PERTYPE_LS;
		  m = -1;
		  /* Get the index for the last ls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_LS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOLS);
		  else
		    c[cn].Phase->lastlsindex = m;
		}
	      else if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Phase->pertype = PERTYPE_BLS;
		  m = -1;
		  /* Get the index for the last bls command */
		  for(l = 0; l < cn; l++)
		    {
		      if(c[l].cnum == CNUM_BLS)
			m = l;
		    }
		  if(m < 0)
		    vt_error(ERR_KILLHARM_NOBLS);
		  else
		    c[cn].Phase->lastblsindex = m;
		}
	      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
		{
		  c[cn].Phase->pertype = PERTYPE_FIXCOLUMN;
		  i++;
		  if(i < argc)
		    increaselinkedcols(p, &(c[cn].Phase->period_linkedcolumn), argv[i], cn);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
		{
		  c[cn].Phase->pertype = PERTYPE_SPECIFIED;
		  k = 0;
		  i++;
		  if(i < argc) {
		    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
		      i++;
		      if(i < argc)
			k = atoi(argv[i]);
		      else
			listcommands(argv[iterm],p);
		    } else i--;
		  } else i--;
		  RegisterDataFromInputList(p,
					    (void *) (&(c[cn].Phase->period)),
					    VARTOOLS_TYPE_DOUBLE,
					    1, cn, 0, 0, NULL, k,
					    "PHASE_PERIOD");
		}
	      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
		{
		  c[cn].Phase->pertype = PERTYPE_FIX;
		  i++;
		  if(i < argc)
		    {
		      c[cn].Phase->fixperiod = atof(argv[i]);
		    }
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"var"))
		{
		  c[cn].Phase->pertype = PERTYPE_VAR;
		  i++;
		  if(i < argc)
		    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Phase->fixperiod_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
		  else
		    listcommands(argv[iterm],p);
		}
	      else if(!strcmp(argv[i],"expr"))
		{
		  c[cn].Phase->pertype = PERTYPE_EXPR;
		  i++;
		  if(i < argc)
		    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Phase->fixperiod_expr));
		  else
		    listcommands(argv[iterm],p);
		}
	      else
		listcommands(argv[iterm],p);
	      i++;
	      if(i < argc) {
		if(!strncmp(argv[i],"T0",2) && strlen(argv[i]) == 2) 
		  {
		    i++;
		    if(i < argc) {
		      if(!strncmp(argv[i],"bls",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Phase->t0type = PERTYPE_BLS;
			  if(c[cn].Phase->pertype != PERTYPE_BLS)
			    {
			      m = -1;
			      /* Get the index for the last bls command */
			      for(l = 0; l < cn; l++)
				{
				  if(c[l].cnum == CNUM_BLS)
				    m = l;
				}
			      if(m < 0)
				vt_error(ERR_KILLHARM_NOBLS);
			      else
				c[cn].Phase->lastblsindex = m;
			    }
			  i++;
			  if(i < argc) {
			    c[cn].Phase->phaseTc = atof(argv[i]);
			  }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"fixcolumn",9) && strlen(argv[i]) == 9)
			{
			  c[cn].Phase->t0type = PERTYPE_FIXCOLUMN;
			  i++;
			  if(i < argc)
			    increaselinkedcols(p, &(c[cn].Phase->T0_linkedcolumn), argv[i], cn);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strncmp(argv[i],"list",4) && strlen(argv[i]) == 4)
			{
			  c[cn].Phase->t0type = PERTYPE_SPECIFIED;
			  k = 0;
			  i++;
			  if(i < argc) {
			    if(!strncmp(argv[i],"column",6) && strlen(argv[i]) == 6) {
			      i++;
			      if(i < argc)
				k = atoi(argv[i]);
			      else
				listcommands(argv[iterm],p);
			    } else i--;
			  } else i--;
			  RegisterDataFromInputList(p,
						    (void *) (&(c[cn].Phase->T0)),
						    VARTOOLS_TYPE_DOUBLE,
						    1, cn, 0, 0, NULL, k,
						    "PHASE_T0");
			}
		      else if(!strncmp(argv[i],"fix",3) && strlen(argv[i]) == 3)
			{
			  c[cn].Phase->t0type = PERTYPE_FIX;
			  i++;
			  if(i < argc) {
			    c[cn].Phase->fixT0 = atof(argv[i]);
			  }
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"var"))
			{
			  c[cn].Phase->t0type = PERTYPE_VAR;
			  i++;
			  if(i < argc)
			    parse_setparam_existingvariable(&(c[cn]), argv[i], &(c[cn].Phase->fixT0_var), VARTOOLS_VECTORTYPE_PERSTARDATA, VARTOOLS_TYPE_DOUBLE);
			  else
			    listcommands(argv[iterm],p);
			}
		      else if(!strcmp(argv[i],"expr"))
			{
			  c[cn].Phase->t0type = PERTYPE_EXPR;
			  i++;
			  if(i < argc)
			    parse_setparam_expr(&(c[cn]), argv[i], &(c[cn].Phase->fixT0_expr));
			  else
			    listcommands(argv[iterm],p);
			}
		      else
			listcommands(argv[iterm],p);
		    }
		    else
		      listcommands(argv[iterm],p);
		  }
		else
		  i--;
	      }
	      else 
		i--;
	    }
	  else
	    listcommands(argv[iterm],p);
	  c[cn].Phase->phasevarname = NULL;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"phasevar")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      if((c[cn].Phase->phasevarname = (char *) malloc((strlen(argv[i])+1))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(c[cn].Phase->phasevarname,"%s",argv[i]);
	    } else
	      i--;
	  }
	  else
	    i--;
	  c[cn].Phase->startphase = 0.0;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"startphase")) {
	      i++;
	      if(i >= argc) listcommands(argv[iterm],p);
	      c[cn].Phase->startphase = atof(argv[i]);
	    } else
	      i--;
	  }
	  else
	    i--;
	  cn++;
	}
      
#ifdef _HAVE_PYTHON
#ifdef DYNAMICLIB
      /*
        -python < "fromfile" commandfile | commandstring >
             [ "init" < "file" initializationfile | initializationstring > |
                "continueprocess" prior_python_command_number ]
             [ "vars" variablelist | 
               [ "invars" inputvariablelist ] [ "outvars" outputvariablelist ] ]
             [ "outputcolumns" variablelist ] [ "skipfail" ] */
      else if(!strcmp(argv[i],"-python"))
	{
	  //if(!p->pythonlibraryloaded)
	  //  LoadVartoolsRunPythonLibrary(p);
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_PYTHON;
	  c[cn].PythonCommand = CreatePythonCommandStruct(p, argv[0]);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParsePythonCommand(&i, argc, argv, p, c[cn].PythonCommand, c, cn))
	    listcommands(argv[iterm],p);
	  cn++;
	}
#endif
#endif

#ifdef _HAVE_R
#ifdef DYNAMICLIB
      /*
        -python < "fromfile" commandfile | commandstring >
             [ "init" < "file" initializationfile | initializationstring > |
                "continueprocess" prior_python_command_number ]
             [ "vars" variablelist | 
               [ "invars" inputvariablelist ] [ "outvars" outputvariablelist ] ]
             [ "outputcolumns" variablelist ] */
      else if(!strcmp(argv[i],"-R"))
	{
	  //if(!p->pythonlibraryloaded)
	  //  LoadVartoolsRunPythonLibrary(p);
	  iterm = i;
	  increaseNcommands(p,&c);
	  c[cn].cnum = CNUM_R;
	  c[cn].RCommand = CreateRCommandStruct(p, argv[0]);
	  i++;
	  if(i >= argc)
	    listcommands(argv[iterm],p);
	  if(ParseRCommand(&i, argc, argv, p, c[cn].RCommand, c, cn))
	    listcommands(argv[iterm],p);
	  cn++;
	}
#endif
#endif

      /* -header */
      else if(!strncmp(argv[i],"-header",7) && strlen(argv[i]) == 7)
	{
	  p->header = 1;
	}
      
      /* -headeronly */
      else if(!strncmp(argv[i],"-headeronly",11) && strlen(argv[i]) == 11)
	{
	  p->headeronly = 1;
	}
      
      /* -showinputlistformat */
      else if(!strcmp(argv[i],"-showinputlistformat"))
	{
	  p->inputlistformat = 1;
	}

      /* -showinputlcformat */
      else if(!strcmp(argv[i],"-showinputlcformat"))
	{
	  p->showinputlcformat = 1;
	}

      /* -tab */
      else if(!strncmp(argv[i],"-tab",4) && strlen(argv[i]) == 4)
	{
	  p->tabflag = 1;
	}
      
      /* -basename */
      else if(!strncmp(argv[i],"-basename",9) && strlen(argv[i]) == 9)
	{
	  p->basename = 1;
	}

      /* -functionlist */
      else if(!strcmp(argv[i],"-functionlist"))
	{
	  PrintVartoolsFunctionList(p);
	}

      /* -inputlcformat var1:col1[:type1[:fmt1][,var2:col2[:vtype2[:fmt2]],...]]
	 ["skipnum" Nskip] ["skipchar" <skipchar1[,skipchar2,...]>]
         ["delimiter" delimiter] */
      else if(!strcmp(argv[i],"-inputlcformat"))
	{
	  if(p->readformatused == 1 || p->inputlcformatused == 1) {
	    vt_error(ERR_TOOMANYREADFORMATINPUTLCFORMAT);
	  }
	  p->inputlcformatused = 1;
	  iterm = i;
	  i++;
	  if(i >= argc)
	    help(argv[iterm],p);
	  if(ParseInputLCFormatString(argv[i], p))
	    help(argv[iterm],p);
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"skipnum")) {
	      i++;
	      if(i >= argc)
		help(argv[iterm],p);
	      p->Nskip = atoi(argv[i]);
	    } else
	      i--;
	  } else
	    i--;
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"skipchar")) {
	      i++;
	      if(i >= argc)
		help(argv[iterm],p);
	      ParseSkipCharString(argv[i],&p->Nskipchar,&p->skipchars);
	    } else {
	      p->Nskipchar = 1;
	      p->skipchars = malloc(1);
	      p->skipchars[0] = '#';
	      i--;
	    }
	  } else {
	    p->Nskipchar = 1;
	    p->skipchars = malloc(1);
	    p->skipchars[0] = '#';
	    i--;
	  }
	  i++;
	  if(i < argc) {
	    if(!strcmp(argv[i],"delimiter")) {
	      i++;
	      if(i >= argc)
		help(argv[iterm],p);
	      if(strlen(argv[i]) == 1) {
		p->lcdelimtype = VARTOOLS_LC_DELIMTYPE_CHAR;
		p->delimchar = argv[i][0];
	      } else {
		p->lcdelimtype = VARTOOLS_LC_DELIMTYPE_STRING;
		p->delimstring = malloc(strlen(argv[i])+1);
		sprintf(p->delimstring,"%s",argv[i]);
	      }
	    }
	    else
	      i--;
	  }
	  else
	    i--;
	}
      
      /* -inlistvars var1:col1[[:\"combinelc\"]:vtype1[:fmt1][,var2:col2[[:\"combinelc\"]:vtyp2[:fmt2]],....]] */
     else if(!strcmp(argv[i],"-inlistvars"))
	{
	  if(p->inlistvars == 1) {
	    vt_error(ERR_TOOMANYINLISTVARS);
	  }
	  p->inlistvars = 1;
	  iterm = i;
	  i++;
	  if(i >= argc)
	    help(argv[iterm],p);
	  if(ParseInListVarsString(argv[i], p))
	    help(argv[iterm],p);
	}

      /* -readformat Nskip ["stringid" colstringid] ["inpututc" format] coljd colmag colsig */
      else if(!strncmp(argv[i],"-readformat",11) && strlen(argv[i]) == 11)
	{
	  if(p->readformatused == 1 || p->inputlcformatused == 1) {
	    vt_error(ERR_TOOMANYREADFORMATINPUTLCFORMAT);
	  }
	  p->readformatused = 1;
	  iterm = i;
	  i++;
	  if(i < argc)
	    p->Nskip = atoi(argv[i]);
	  else
	    help(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"stringid",8) && strlen(argv[i]) == 8)
		{
		  p->readimagestring = 1;
		  i++;
		  if(i < argc)
		    p->colstringid = atoi(argv[i]);
		  else
		    help(argv[iterm],p);
		  i++;
		}
	    }
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"inpututc",8) && strlen(argv[i]) == 8)
		{
		  p->inputUTC = 1;
		  i++;
		  if(i < argc)
		    sprintf(p->UTCformat,"%s",argv[i]);
		  else
		    help(argv[iterm],p);
		  i++;
		}
	    }
	  if(i < argc)
	    p->coljd = atoi(argv[i]);
	  else
	    help(argv[iterm],p);
	  i++;
	  if(i < argc)
	    p->colmag = atoi(argv[i]);
	  else
	    help(argv[iterm],p);
	  i++;
	  if(i < argc)
	    p->colsig = atoi(argv[i]);
	  else
	    help(argv[iterm],p);

	  if(p->coljd < 0 || p->colmag < 0 || p->colsig < 0)
	    vt_error(ERR_READFORMAT);
	  if(p->readimagestring)
	    {
	      if(p->colstringid <= 0)
		vt_error(ERR_READFORMAT);
	    }

	}

      /* -readall */
      else if(!strncmp(argv[i],"-readall",8) && strlen(argv[i]) == 8)
	{
	  p->readallflag = 1;
	}

      /* -ascii */
      else if(!strncmp(argv[i],"-ascii",6) && strlen(argv[i]) == 6)
	{
	  p->ascii = 1;
	}

      else if(!strcmp(argv[i],"-binaryperiodogram"))
	{
	  p->ascii = 0;
	}

      /* -jdtol jdtol */
      else if(!strncmp(argv[i],"-jdtol",6) && strlen(argv[i]) == 6)
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    p->JDTOL = atof(argv[i]);
	  else
	    help(argv[iterm],p);
	}
      
      /* -matchstringid */
      else if(!strncmp(argv[i],"-matchstringid",14) && strlen(argv[i]) == 14)
	{
	  p->matchstringid = 1;
	}

      /* -columnsuffix suffixstring */
      else if(!strcmp(argv[i],"-columnsuffix"))
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      if(p->next_command_outcolumn_suffix != NULL) {
		free(p->next_command_outcolumn_suffix);
		p->next_command_outcolumn_suffix = NULL;
	      }
	      if((p->next_command_outcolumn_suffix = (char *) malloc((strlen(argv[i])+1)*sizeof(char))) == NULL)
		vt_error(ERR_MEMALLOC);
	      sprintf(p->next_command_outcolumn_suffix,"%s",argv[i]);
	    }
	  else
	    help(argv[iterm],p);
	}

      /* -nobuffer */
      else if(!strncmp(argv[i],"-nobuffer",9) && strlen(argv[i]) == 9)
	{
	  setvbuf(stdout, NULL, _IOLBF, 512 );
	}

      /* -bufferlines */
      else if(!strcmp(argv[i],"-bufferlines"))
	{
	  iterm = i;
	  i++;
	  if(i < argc) {
	    p->Nbuffs_free = atoi(argv[i]);
	    p->Nbuffs_free_user_set = 1;
	  }
	  else
	    help(argv[iterm],p);
	}

      /* -setlcname <name>: override the "stdin" placeholder set when
         -i - is in use.  Applied after the full argv has been parsed
         (we do not yet know whether -i or -l was given when this token
         is encountered).  Has no effect when reading a real on-disk
         LC or list. */
      else if(!strcmp(argv[i],"-setlcname"))
	{
	  iterm = i;
	  i++;
	  if(i < argc) {
	    if(p->setlcname != NULL) free(p->setlcname);
	    p->setlcname = strdup(argv[i]);
	    if(p->setlcname == NULL)
	      vt_error(ERR_MEMALLOC);
	  }
	  else
	    help(argv[iterm],p);
	}

      /* -listcommands */
      else if(!strncmp(argv[i],"-listcommands",13) && strlen(argv[i]) == 13)
	{
	  if(i + 1 == argc)
	    listcommands(NULL,p);
	  else
	    listcommands(argv[i+1],p);
	}

      /* -help */
      else if(!strncmp(argv[i],"-help",5) && strlen(argv[i]) == 5)
	{
	  if(i + 1 == argc)
	    help(NULL, p);
	  else
	    help(argv[i+1],p);
	}

      /* -example */
      else if(!strncmp(argv[i],"-example",8) && strlen(argv[i]) == 8)
	{
	  if(i + 1 < argc)
	    example(argv[i+1],p);
	  else
	    help(argv[i],p);
	}

      /* -quiet */
      else if(!strncmp(argv[i],"-quiet",6) && strlen(argv[i]) == 6)
	{
	  p->quiet_mode=1;
	}

      /* -randseed seed */
      else if(!strncmp(argv[i],"-randseed",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"time",4) && strlen(argv[i]) == 4)
		{
		  p->randseed = time(NULL);
		}
	      else
		p->randseed = atoi(argv[i]);
	    }
	  else
	    help(argv[iterm],p);
	}
      
      /* -numbercolumns */
      else if(!strncmp(argv[i],"-numbercolumns",14) && strlen(argv[i]) == 14)
	{
	  p->numbercolumns=1;
	}

      /* -redirectstats statsfile [\"append\"] */
      else if(!strncmp(argv[i],"-redirectstats",14) && strlen(argv[i]) == 14)
	{
	  p->redirectstats = 1;
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      sprintf(p->redirectstatsname,"%s",argv[i]);
	    }
	  else
	    help(argv[iterm],p);
	  i++;
	  if(i < argc)
	    {
	      if(!strncmp(argv[i],"append",6) && strlen(argv[i]) == 6)
		p->redirectstatsappend = 1;
	      else
		i--;
	    }
	  else i--;
	}

      /* -oneline */
      else if(!strncmp(argv[i],"-oneline",8) && strlen(argv[i]) == 8)
	{
	  p->oneline=1;
	}

      /* -startcommandnumber N — offset added to every command's auto-
	 generated output-column suffix.  Primary use case is pyvartools
	 chained-command communication. */
      else if(!strncmp(argv[i],"-startcommandnumber",19) && strlen(argv[i]) == 19)
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      p->startcommandnumber = atoi(argv[i]);
	      if(p->startcommandnumber < 0) {
		fprintf(stderr,
			"Error: -startcommandnumber requires a non-negative integer argument.\n");
		exit(ERR_USAGE);
	      }
	    }
	  else
	    help(argv[iterm],p);
	}

      /* -printallscalars — emit VARTOOLS_SCALAR:name = value lines in the
	 -oneline block for every per-star variable that is not an OUTCOLUMN.
	 Requires -oneline. */
      else if(!strncmp(argv[i],"-printallscalars",16) && strlen(argv[i]) == 16)
	{
	  p->printallscalars = 1;
	}

#ifdef PARALLEL
      /* -parallel Nproc */
      else if(!strncmp(argv[i],"-parallel",9) && strlen(argv[i]) == 9)
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      p->Nproc_allow = atoi(argv[i]);
	      if(p->Nproc_allow <= 0) {
		vt_error(ERR_NPROC_TOO_SMALL);
	      }
	    }
	  else
	    help(argv[iterm],p);
	}
#endif

#ifdef VARTOOLS_VERSION
      /* -version */
      else if(!strcmp(argv[i],"-version"))
	{
	  p->showversion = 1;
	}
#endif

      /* -log-command-line */
      else if(!strcmp(argv[i],"-log-command-line"))
	{
	  p->logcmd = 1;
	}

#ifdef DYNAMICLIB
      /* -L libraryfile */
      else if(!strcmp(argv[i],"-L"))
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      if(load_user_library(argv[i],p,0))
		vt_error2(ERR_OPEN_LIBRARY,argv[i]);
	    }
	  else
	    help(argv[iterm],p);
	}

      /* -F libraryfile */
      else if(!strcmp(argv[i],"-F"))
	{
	  iterm = i;
	  i++;
	  if(i < argc)
	    {
	      if(load_userfunction_library(argv[i],p))
		vt_error2(ERR_OPEN_LIBRARY,argv[i]);
	    }
	  else
	    help(argv[iterm],p);
	}

      /* -f functiondefinition */
      else if(!strcmp(argv[i],"-f"))
	{
	  iterm = i;
	  i++;
	  if(i >= argc)
	    help(argv[iterm],p);
	  ParseDefineAnalyticUserFunction(p,argv[i]);
	}

      /* User Commands */
      else if(CheckIfUserCommandIsCalled(p,c,cn,argv[i]))
	{
	  iterm = i;

	  i++;
	  ParseCL_UserCommand(p,&(c[cn]),&i,&(argv[0]),argc);

	  /* Set up any linked columns */
	  SetLinkedColumns_UserCommand(p,&(c[cn]),cn);

	  cn++;
	}
#endif

      else if(!strcmp(argv[i],"-skipmissing"))
	{
	  p->skipmissing = 1;
	}

      else if(!strcmp(argv[i],"-fitsdropnan"))
	{
	  p->fitsdropnan = 1;
	}

      else if(!strcmp(argv[i],"-noskipempty"))
	{
	  p->skipempty = 0;
	}

      else
	listcommands(argv[i],p);

    }

  Ncommands = p->Ncommands;

  /* Quit if there isn't anything to read in, or if there are no commands */
  if(!p->fileflag && !p->listflag && !p->headeronly && !p->inputlistformat
     && !p->showinputlcformat)
    usage(argv[0]);

  if(Ncommands < 1)
    vt_error(ERR_USAGE);

  /* Set the default skipchar if the inputlcformat option was not given */
  if(p->Nskipchar == 0 && p->skipchars == NULL) {
    p->Nskipchar = 1;
    p->skipchars = malloc(1);
    p->skipchars[0] = '#';
  }

  /* Quit if we're matching on string id but the string id column isn't specified */
  if((p->matchstringid || p->requirestringid) && !p->readimagestring)
    vt_error(ERR_NOSTRINGIDCOLUMN);

  /* Make sure that -readall flag is not set if there are any -copylc commands */
  if(p->readallflag && p->Ncopycommands > 0)
    vt_error(ERR_READALL_ANDCOPYLC);

  if(!p->combinelcs && p->combinelcinfo != NULL)
    vt_error(ERR_COMBINELCINLISTVARS_NOTINLIST);

  /* If we don't have a list, make sure that there aren't any commands that require a list */
  if(p->fileflag && !p->headeronly && !p->inputlistformat 
     && !p->showinputlcformat)
    {
      for(j=0;j<Ncommands;j++)
	{
	  if(c[j].cnum == CNUM_ENSEMBLERESCALESIG)
	    vt_error(ERR_NEEDLIST);
#ifdef _HAVE_GSL
	  else if(c[j].cnum == CNUM_ADDNOISE)
	    {
	      if(c[j].AddNoise->gammaval_type == PERTYPE_SPECIFIED ||
		 c[j].AddNoise->sig_r_type == PERTYPE_SPECIFIED ||
		 c[j].AddNoise->sig_w_type == PERTYPE_SPECIFIED)
		{
		  vt_error(ERR_NEEDLIST);
		}
	    }
#endif
#ifdef DYNAMICLIB
	  else if(c[j].cnum == CNUM_USERCOMMAND)
	    {
	      if(c[j].UserCommand->Ninlist > 0)
		vt_error(ERR_NEEDLIST);
	    }
#endif
	  else if(c[j].cnum == CNUM_CONVERTTIME)
	    {
	      if((c[j].ConvertTime->useradec 
		  && c[j].ConvertTime->radec_source == VARTOOLS_SOURCE_INLIST) ||
		 (c[j].ConvertTime->useppm
		  && c[j].ConvertTime->ppm_source == VARTOOLS_SOURCE_INLIST) ||
		 (c[j].ConvertTime->useinput_radec
		  && c[j].ConvertTime->inputradec_source == VARTOOLS_SOURCE_INLIST) ||
		 (c[j].ConvertTime->useinputppm
		  && c[j].ConvertTime->inputppm_source == VARTOOLS_SOURCE_INLIST))
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_FINDBLENDS)
	    vt_error(ERR_NEEDLIST);
	  else if(c[j].cnum == CNUM_KILLHARM)
	    { 
	      if(c[j].Killharm->pertype == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_INJECTHARM)
	    {
	      if(c[j].Injectharm->pertype == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	      for(l=0;l<=c[j].Injectharm->Nharm;l++)
		{
		  if(c[j].Injectharm->harm_amptype[l] == PERTYPE_SPECIFIED)
		    vt_error(ERR_NEEDLIST);
		  if(c[j].Injectharm->harm_phasetype[l] == PERTYPE_SPECIFIED)
		    vt_error(ERR_NEEDLIST);
		}
	      for(l=0;l<c[j].Injectharm->Nsubharm;l++)
		{
		  if(c[j].Injectharm->subharm_amptype[l] == PERTYPE_SPECIFIED)
		    vt_error(ERR_NEEDLIST);
		  if(c[j].Injectharm->subharm_phasetype[l] == PERTYPE_SPECIFIED)
		    vt_error(ERR_NEEDLIST);
		}
	    }
	  else if(c[j].cnum == CNUM_INJECTTRANSIT)
	    {
	      for(l=0;l<c[j].Injecttransit->Nparam;l++)
		{
		  if(c[j].Injecttransit->paramtype[l] == PERTYPE_SPECIFIED)
		    vt_error(ERR_NEEDLIST);
		}
	    }
	  else if(c[j].cnum == CNUM_STARSPOT)
	    {
	      if(c[j].Starspot->pertype == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_PHASE)
	    {
	      if(c[j].Phase->pertype == PERTYPE_SPECIFIED || 
		 c[j].Phase->t0type == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_FIXPERBLS)
	    {
	      if(c[j].BlsFixPer->pertype == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_GETLSAMPTHRESH)
	    {
	      if(c[j].GetLSAmpThresh->pertype == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_MICROLENS)
	    {
	      if(c[j].MicroLens->f0_source == PERTYPE_SPECIFIED ||
		 c[j].MicroLens->f1_source == PERTYPE_SPECIFIED ||
		 c[j].MicroLens->u0_source == PERTYPE_SPECIFIED ||
		 c[j].MicroLens->t0_source == PERTYPE_SPECIFIED ||
		 c[j].MicroLens->tmax_source == PERTYPE_SPECIFIED)
		vt_error(ERR_NEEDLIST);
	    }
	  else if(c[j].cnum == CNUM_DIFFFLUXTOMAG)
	    vt_error(ERR_NEEDLIST);
	  else if(c[j].cnum == CNUM_TFA)
	    vt_error(ERR_NEEDLIST);
	  else if(c[j].cnum == CNUM_TFA_SR)
	    vt_error(ERR_NEEDLIST);
	  else if(c[j].cnum == CNUM_SYSREM)
	    vt_error(ERR_NEEDLIST);
	}
      if(p->readallflag)
	vt_error(ERR_NEEDLIST);
    }

  /* -startcommandnumber support: for any command that does not already have
     an explicit -columnsuffix, synthesize one from the command's position
     plus the user-supplied offset.  Done after all commands have been parsed
     so InitCommands / addcolumn see the correct suffix when they register
     output columns.  If startcommandnumber is 0 (the default) there is
     nothing to do — output columns behave exactly as before. */
  if(p->startcommandnumber > 0)
    {
      int _ci;
      char _buf[32];
      for(_ci = 0; _ci < p->Ncommands; _ci++) {
	if(c[_ci].command_outcolumn_suffix == NULL) {
	  snprintf(_buf, sizeof(_buf), "%d", _ci + p->startcommandnumber);
	  if((c[_ci].command_outcolumn_suffix =
	      (char *) malloc((strlen(_buf) + 1) * sizeof(char))) == NULL)
	    vt_error(ERR_MEMALLOC);
	  strcpy(c[_ci].command_outcolumn_suffix, _buf);
	}
      }
    }

  /* -printallscalars requires -oneline for its output to be parseable. */
  if(p->printallscalars && !p->oneline)
    {
      fprintf(stderr,
	      "Error: -printallscalars requires -oneline output mode.\n");
      exit(ERR_USAGE);
    }

  /* Auto-scale the output buffer ring with -parallel.  In parallel mode
     a thread that finishes a light curve can render its row only if a
     free buffer is available; otherwise it must drain the full stack
     itself.  When the ring size is smaller than the number of threads,
     effective parallelism is capped at the ring size.  To avoid that
     surprise for users who pass -parallel N > VARTOOLS_DEFAULT_NOUTPUT_BUFFERS
     and aren't aware of -bufferlines, scale the ring to 2*Nproc_allow
     by default.  -bufferlines explicitly given by the user always
     wins. */
#ifdef PARALLEL
  if(!p->Nbuffs_free_user_set && p->Nproc_allow > 0)
    {
      int _auto = 2 * p->Nproc_allow;
      if(_auto > p->Nbuffs_free)
	p->Nbuffs_free = _auto;
    }
#endif

  /* -setlcname <name>: only meaningful when -i - was used (single LC
     read from stdin).  Quietly ignored otherwise.  Overwrites the
     "stdin" placeholder that -i - puts into lcnames[0] up above. */
  if(p->setlcname != NULL && p->fileflag && p->readfromstdinflag
     && p->Nlcs > 0 && p->lcnames != NULL && p->lcnames[0] != NULL)
    {
      sprintf(p->lcnames[0], "%s", p->setlcname);
    }

  *cptr = c;
  if(tmpbuf != NULL) free(tmpbuf);
}
