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

/* Functions for displaying syntax and help for commands - these are part of the vartools program by J. Hartman */

int listcommands_noexit(char *c, ProgramData *p, OutText *s)
{
  int commandfound = 0;
  int i;

#ifdef USECFITSIO

  if(c == NULL || (!strcmp(c,"-addfitskeyword")))
    {
      printtostring(s, "-addfitskeyword\n");
      printtostring(s, "\tkeyword\n");
      printtostring(s, "\t[\"combinelc\" lcnumvar]\n");
      printtostring(s,"\t<\"TDOUBLE\" | \"TINT\" | \"TLONG\" | \"TSTRING\">\n");
      printtostring(s,"\t<\"fix\" val | \"var\" variable>\n");
      printtostring(s,"\t[\"comment\" commentstring]\n");
      printtostring(s,"\t[\"primary\" | \"extension\"]\n");
      printtostring(s,"\t[\"append\" | \"update\"]\n");
      commandfound = 1;
    }

#endif

  if(c == NULL || (!strncmp(c,"-addnoise",9) && strlen(c) == 9))
    {
      printtostring(s,
		    "-addnoise\n");
      printtostring(s,
		    "\t<   \"white\"\n");
      printtostring(s,
		    "\t\t\t<\"sig_white\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t  | \"squareexp\"\n");
      printtostring(s,
		    "\t\t\t<\"rho\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_red\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_white\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t[\"bintime\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>]\n");
      printtostring(s,
		    "\t  | \"exp\"\n");
      printtostring(s,
		    "\t\t\t<\"rho\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_red\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_white\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t[\"bintime\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>]\n");
      printtostring(s,
		    "\t  | \"matern\"\n");
      printtostring(s,
		    "\t\t\t<\"nu\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"rho\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_red\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_white\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t[\"bintime\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>]\n");
#ifdef _HAVE_GSL
      printtostring(s,
		    "\t  | \"wavelet\n");
      printtostring(s,
		    "\t\t\t<\"gamma\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_red\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
      printtostring(s,
		    "\t\t\t<\"sig_white\" <\"fix\" val | \"var\" varname | \"expr\" expression | \"list\" [\"column\" col]>>\n");
#endif
      printtostring(s,
	"\t>\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-alarm",6) && strlen(c) == 6))
    {
      printtostring(s, "-alarm [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-aov",4) && strlen(c) == 4))
    {
      printtostring(s,
		    "-aov [\"Nbin\" <\"var\" Nbinvar | \"expr\" Nbinexpr | Nbin>]\n");
      printtostring(s,
		    "\t<\"var\" minpvar | \"expr\" minpexpr | minp>\n");
      printtostring(s,
		    "\t<\"var\" maxpvar | \"expr\" maxpexpr | maxp>\n");
      printtostring(s,
		    "\t<\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>\n");
      printtostring(s,
		    "\t<\"var\" finetunevar | \"expr\" finetuneexpr | finetune>\n");
      printtostring(s,
		    "\tNpeaks operiodogram [outdir]\n");
      printtostring(s,
		    "\t[\"whiten\"] [\"clip\" clip clipiter] [\"uselog\"]\n");
      printtostring(s,
		    "\t[\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\" | \"fix\" period\n");
      printtostring(s,
		    "\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t| \"fixcolumn\" <colname | colnum>>]\n");
      printtostring(s,
		    "\t[\"reportharmonics\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-PDM",4) && strlen(c) == 4))
    {
      printtostring(s,"-PDM <\"step\" | \"linterp\" | \"multicover\" | \"tophat\" | \"gauss\">\n");
      printtostring(s,"\t[\"Nbin\" <\"var\" Nbinvar | \"expr\" Nbinexpr | Nbin>]\n");
      printtostring(s,"\t[\"Nc\" <\"var\" Ncvar | \"expr\" Ncexpr | Nc>]\n");
      printtostring(s,"\t[\"dphi\" <\"var\" dphivar | \"expr\" dphiexpr | dphi>]\n");
      printtostring(s,"\t<\"var\" minpvar | \"expr\" minpexpr | minp>\n");
      printtostring(s,"\t<\"var\" maxpvar | \"expr\" maxpexpr | maxp>\n");
      printtostring(s,"\t<\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>\n");
      printtostring(s,"\t<\"var\" finetunevar | \"expr\" finetuneexpr | finetune>\n");
      printtostring(s,"\tNpeaks operiodogram [outdir]\n");
      printtostring(s,"\t[\"clip\" clip clipiter] [\"noerr\"] [\"whiten\"]\n");
      printtostring(s,"\t[\"fixperiodSNR\" <\"aov\" | \"ls\" | \"pdm\" | \"injectharm\" | \"fix\" period\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>>]\n");
      printtostring(s,"\t[\"bootstrap\" Nboot] [\"reportharmonics\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-FTP",4) && strlen(c) == 4))
    {
      printtostring(s,"-FTP <\"file\" template_file\n");
      printtostring(s,"\t| \"fitlc\" lc_path\n");
      printtostring(s,"\t\t<\"ascii\" t_col mag_col err_col\n");
      printtostring(s,"\t\t| \"fits\" t_colname mag_colname err_colname>\n");
      printtostring(s,"\t\tNharm period\n");
      printtostring(s,"\t| \"inline\" Nharm\n");
      printtostring(s,"\t\t<\"var\" c1var | \"expr\" c1expr | c1>\n");
      printtostring(s,"\t\t<\"var\" s1var | \"expr\" s1expr | s1> ...\n");
      printtostring(s,"\t\t<\"var\" cNvar | \"expr\" cNexpr | cN>\n");
      printtostring(s,"\t\t<\"var\" sNvar | \"expr\" sNexpr | sN>   (2*(Nharm+1) specs)\n");
      printtostring(s,"\t| \"filelist\" [\"column\" colnum]>\n");
      printtostring(s,"\t<\"var\" minpvar | \"expr\" minpexpr | minp>\n");
      printtostring(s,"\t<\"var\" maxpvar | \"expr\" maxpexpr | maxp>\n");
      printtostring(s,"\t<\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>\n");
      printtostring(s,"\t<\"var\" finetunevar | \"expr\" finetuneexpr | finetune>\n");
      printtostring(s,"\tNpeaks operiodogram [outdir]\n");
      printtostring(s,"\t[\"clip\" clip clipiter] [\"noerr\"] [\"posamponly\"] [\"whiten\"]\n");
      printtostring(s,"\t[\"fixperiodSNR\" <\"aov\" | \"ls\" | \"pdm\" | \"ftp\" | \"injectharm\" | \"fix\" period\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>>]\n");
      printtostring(s,"\t[\"bootstrap\" Nboot] [\"reportharmonics\"] [\"maskpoints\" maskvar]\n");
      printtostring(s,"\t[\"method\" <\"auto\" | \"brute\" | \"poly\" | \"verify\">]\n");
      printtostring(s,"\t[\"sums\" <\"auto\" | \"direct\" | \"nfft\">]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-aov_harm",9) && strlen(c) == 9))
    {
      printtostring(s,"-aov_harm\n");
      printtostring(s,"\t<\"var\" Nharmvar | \"expr\" Nharmexpr | Nharm>\n");
      printtostring(s,"\t<\"var\" minpvar | \"expr\" minpexpr | minp>\n");
      printtostring(s,"\t<\"var\" maxpvar | \"expr\" maxpexpr | maxp>\n");
      printtostring(s,"\t<\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>\n");
      printtostring(s,"\t<\"var\" finetunevar | \"expr\" finetuneexpr | finetune>\n");
      printtostring(s,"\tNpeaks operiodogram [outdir]\n");
      printtostring(s,
		    "\t[\"whiten\"] [\"clip\" clip clipiter]\n");
      printtostring(s,
		    "\t[\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\" | \"fix\" period\n");
      printtostring(s,
		    "\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t| \"fixcolumn\" <colname | colnum>>]\n");
      printtostring(s,
		    "\t[\"reportharmonics\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-autocorrelation",16) && strlen(c) == 16))
    {
      printtostring(s,"-autocorrelation <\"var\" startvar | \"expr\" startexpr | start> <\"var\" stopvar | \"expr\" stopexpr | stop> <\"var\" stepvar | \"expr\" stepexpr | step> outdir [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-beyondNsigma",13) && strlen(c) == 13))
    {
      printtostring(s,"-beyondNsigma [\"Nvalues\" N1,N2,...,Nk] [\"useMAD\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-binlc",6) && strlen(c) == 6))
    {
      printtostring(s,"-binlc <\"average\" | \"median\" | \"weightedaverage\">\n");
      printtostring(s,"\t<\"binsize\" <\"var\" bsvar | \"expr\" bsexpr | binsize> | \"nbins\" <\"var\" nbvar | \"expr\" nbexpr | nbins>>\n");
      printtostring(s,"\t[\"bincolumns\" var1[:stats1][,var2[:stats2],...]]\n");
      printtostring(s,"\t[\"T0\"\n");
      printtostring(s,"\t\t<\"fix\" T0val | \"var\" varname | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,"\t\t \"expr\" expression>]\n");
      printtostring(s,"\t[\"binshift\" <\"var\" bsvar | \"expr\" bsexpr | binshift>]\n");
      printtostring(s,"\t<\"tcenter\" | \"taverage\" | \"tmedian\" | \"tnoshrink\" [\"bincolumnsonly\"]>\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-BLS",4) && strlen(c) == 4))
    {
      printtostring(s,"-BLS\n");
      printtostring(s,"\t<\"r\" <\"var\" rminvar | \"expr\" rminexpr | rmin>\n");
      printtostring(s,"\t\t<\"var\" rmaxvar | \"expr\" rmaxexpr | rmax> | \n");
      printtostring(s,"\t \"q\" <\"var\" qminvar | \"expr\" qminexpr | qmin>\n");
      printtostring(s,"\t\t<\"var\" qmaxvar | \"expr\" qmaxexpr | qmax> | \n");
      printtostring(s,"\t \"density\" <\"var\" rhovar | \"expr\" rhoexpr | rho>\n");
      printtostring(s,"\t\t<\"var\" minexpdurfracvar | \"expr\" minexpdurfracexpr | minexpdurfrac>\n");
      printtostring(s,"\t\t<\"var\" maxexpdurfracvar | \"expr\" maxexpdurfracexpr | maxexpdurfrac>>\n");
      printtostring(s,"\t<\"var\" minpervar | \"expr\" minperexpr | minper>\n");
      printtostring(s,"\t<\"var\" maxpervar | \"expr\" maxperexpr | maxper>\n");
      printtostring(s,"\t<\"nf\" <\"var\" nfreqvar | \"expr\" nfreqexpr | nfreq> |\n");
      printtostring(s,"\t \"df\" <\"var\" dfreqvar | \"expr\" dfreqexpr | dfreq> |\n");
      printtostring(s,"\t \"optimal\" <\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>>\n");
      printtostring(s,"\t<\"var\" nbinsvar | \"expr\" nbinsexpr | nbins>\n");
      printtostring(s,"\ttimezone Npeak outperiodogram [outdir] omodel [model_outdir]\n");
      printtostring(s,"\tcorrectlc [\"extraparams\"] [\"fittrap\"] [\"nobinnedrms\"]\n");
      printtostring(s,"\t[\"ophcurve\" outdir phmin phmax phstep]\n");
      printtostring(s,"\t[\"ojdcurve\" outdir jdstep]\n");
      printtostring(s,"\t[\"stepP\" | \"steplogP\"]\n");
      printtostring(s,"\t[\"adjust-qmin-by-mindt\" [\"reduce-nbins\"]]\n");
      printtostring(s,"\t[\"reportharmonics\"]\n");
      printtostring(s,"\t[\"mergepeakdf\" < \"transit\" mult | factor >]\n");
      printtostring(s,"\t[\"medsn\" [\"medwindow\" window] [\"fixedsteps\"] [\"innerN\" N] [\"outerN\" N] [\"useforpeaks\"]]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-BLSFixPer",10) && strlen(c) == 10))
    {
      printtostring(s,"-BLSFixPer <\"aov\" | \"ls\" | \"list\" [\"column\" col]\n");
      printtostring(s,"\t\t| \"fix\" period |  \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"expr\" expr>\n");
      printtostring(s,"\t<\"r\" rmin rmax | \"q\" qmin qmax >\n");
      printtostring(s,"\tnbins timezone omodel [model_outdir] correctlc [\"fittrap\"]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-BLSFixDurTc")))
    {
      printtostring(s,"-BLSFixDurTc\n");
      printtostring(s,"\t<\"duration\" <\"fix\" dur | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>>\n");
      printtostring(s,"\t<\"Tc\" <\"fix\" Tc | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>>\n");
      printtostring(s,"\t[\"fixdepth\" <\"fix\" depth | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>\n");
      printtostring(s,"\t\t[\"qgress\" <\"fix\" qgress | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t\t| \"list\" [\"column\" col]>]]\n");
      printtostring(s,"\t<\"var\" minpvar | \"expr\" minpexpr | minper> <\"var\" maxpvar | \"expr\" maxpexpr | maxper> <\"var\" nfvar | \"expr\" nfexpr | nfreq> timezone\n");
      printtostring(s,"\tNpeak outperiodogram [outdir] omodel [model_outdir]\n");
      printtostring(s,"\tcorrectlc [\"fittrap\"]\n");
      printtostring(s,"\t[\"ophcurve\" outdir phmin phmax phstep]\n");
      printtostring(s,"\t[\"ojdcurve\" outdir jdstep]\n");
      printtostring(s,"\t[\"mergepeakdf\" < \"transit\" mult | factor >]\n");
      printtostring(s,"\t[\"medsn\" [\"medwindow\" window] [\"fixedsteps\"] [\"innerN\" N] [\"outerN\" N] [\"useforpeaks\"]]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-BLSFixPerDurTc")))
    {
      printtostring(s,"-BLSFixPerDurTc\n");
      printtostring(s,"\t<\"period\" <\"fix\" per | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>>\n");
      printtostring(s,"\t<\"duration\" <\"fix\" dur | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>>\n");
      printtostring(s,"\t<\"Tc\" <\"fix\" Tc | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>>\n");
      printtostring(s,"\t[\"fixdepth\" <\"fix\" depth | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t| \"list\" [\"column\" col]>\n");
      printtostring(s,"\t\t[\"qgress\" <\"fix\" qgress | \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,"\t\t\t| \"list\" [\"column\" col]>]]\n");
      printtostring(s,"\ttimezone omodel [model_outdir]\n");
      printtostring(s,"\tcorrectlc [\"fittrap\"]\n");
      printtostring(s,"\t[\"ophcurve\" outdir phmin phmax phstep]\n");
      printtostring(s,"\t[\"ojdcurve\" outdir jdstep] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-changeerror",12) && strlen(c) == 12))
    {
      printtostring(s,"-changeerror [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-changevariable")))
    {
      printtostring(s,"-changevariable <\"t\" | \"mag\" | \"err\" | \"id\"> var\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-chi2",5) && strlen(c) == 5))
    {
      printtostring(s,"-chi2 [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-chi2bin",8) && strlen(c) == 8))
    {
      printtostring(s,"-chi2bin Nbin bintime1...bintimeN [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-clip",5) && strlen(c) == 5))
    {
      printtostring(s,"-clip <\"var\" sigclipvar | \"expr\" sigclipexpr | sigclip> <\"var\" itervar | \"expr\" iterexpr | iter> [\"niter\" <\"var\" nvar | \"expr\" nexpr | n>] [\"median\"] [\"markclip\" var [\"noinitmark\"]]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-CodyM",6) && strlen(c) == 6))
    {
      printtostring(s,"-CodyM \"trendwindow\" <\"var\" varname | \"expr\" exprstring | trendwindow>\n");
      printtostring(s,"\t[\"outlierwindow\" <\"var\" varname | \"expr\" exprstring | outlierwindow>]\n");
      printtostring(s,"\t[\"sigclip\" <\"var\" varname | \"expr\" exprstring | sigclip>]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-CodyQ",6) && strlen(c) == 6))
    {
      printtostring(s,"-CodyQ <\"aov\" | \"ls\" | \"bls\" | \"pdm\" | \"ftp\" | \"injectharm\" |\n");
      printtostring(s,"\t\"fix\" period | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,"\t\"list\" [\"column\" col] | \"var\" varname | \"expr\" exprstring>\n");
      printtostring(s,"\t\"trendwindow\" <\"var\" varname | \"expr\" exprstring | trendwindow>\n");
      printtostring(s,"\t[\"phasesmooth\" <\"var\" varname | \"expr\" exprstring | phasesmooth>]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-converttime",12) && strlen(c) == 12))
    {
      printtostring(s,"-converttime\n");
      printtostring(s,"\t<\"input\" <\"mjd\" | \"jd\" | \"hjd\" | \"bjd\" >>\n");
      printtostring(s,"\t[\"inputsubtract\" value] [\"inputsys-tdb\" | \"inputsys-utc\"]\n");
      printtostring(s,"\t<\"output\" <\"mjd\" | \"jd\" | \"hjd\" | \"bjd\" >>\n");
      printtostring(s,"\t[\"outputsubtract\" value] [\"outputsys-tdb\" | \"outputsys-utc\"]\n");
      printtostring(s,"\t[\"radec\" <\"list\" [\"column\" col] | \"fix\" raval decval |\n");
      printtostring(s,"\t\t\t\"expr\" raexpr decexpr | \"perJD expr\" raexpr decexpr |\n");
      printtostring(s,"\t\t\t\"perJD fromlc\" ralccol declccol>\n");
      printtostring(s,"\t\t[\"epoch\" epoch]]\n");
      printtostring(s,"\t[\"ppm\" <\"list\" [\"column\" col] | \"fix\" mu_ra mu_dec>]\n");
      printtostring(s,"\t[\"input-radec\" <\"list\" [\"column\" col] | \"fix\" raval decval |\n");
      printtostring(s,"\t\t\t\"expr\" raexpr decexpr | \"perJD expr\" raexpr decexpr |\n");
      printtostring(s,"\t\t\t\"perJD fromlc\" ralccol declccol>\n");
      printtostring(s,"\t\t[\"epoch\" epoch]]\n");
      printtostring(s,"\t[\"input-ppm\" <\"list\" [\"column\" col] | \"fix\" mu_ra mu_dec>]\n");      
      printtostring(s,"\t[\"ephemfile\" file] [\"leapsecfile\" file] [\"planetdatafile\" file]\n");
      printtostring(s,"\t[\"observatory\" < code | \"show-codes\">\n");
      printtostring(s,"\t\t| \"coords [\"xyz\"]\"\n");
      printtostring(s,"\t\t\t<\"fix\" latitude[deg] longitude[deg_E] altitude[m]\n");
      printtostring(s,"\t\t\t| \"list\" [\"column\" collat collong colalt]\n");
      printtostring(s,"\t\t\t| \"expr\" [latexpr longexpr altexpr]\n");
      printtostring(s,"\t\t\t| \"fromlc\" collat collong colalt>]\n");
      printtostring(s,"\t\t\t| \"lcexpr\" [latexpr longexpr altexpr]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-copylc")))
    {
      printtostring(s,"-copylc Ncopies\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-decorr",7) && strlen(c) == 7))
    {
      printtostring(s,"-decorr correctlc zeropointterm subtractfirstterm Nglobalterms globalfile1\n");
      printtostring(s,"\torder1 ... Nlcterms lccolumn1 lcorder1 ... omodel\n");
      printtostring(s,"\t[model_outdir] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-dftclean",9) && strlen(c) == 9))
    {
      printtostring(s,"-dftclean <\"var\" nbvar | \"expr\" nbexpr | nbeam>\n");
      printtostring(s,"\t[\"maxfreq\" <\"var\" mfvar | \"expr\" mfexpr | maxf>] [\"outdspec\" dspec_outdir]\n");
      printtostring(s,"\t[\"finddirtypeaks\" Npeaks [\"clip\" <\"var\" cvar | \"expr\" cexpr | clip> clipiter]]\n");
      printtostring(s,"\t[\"outwfunc\" wfunc_outdir]\n");
      printtostring(s,"\t[\"clean\" <\"var\" gvar | \"expr\" gexpr | gain> <\"var\" snvar | \"expr\" snexpr | SNlimit>\n");
      printtostring(s,"\t\t[\"outcbeam\" cbeam_outdir]\n");
      printtostring(s,"\t[\"outcspec\" cspec_outdir]\n");
      printtostring(s,"\t[\"findcleanpeaks\" Npeaks [\"clip\" <\"var\" cvar | \"expr\" cexpr | clip> clipiter]]]\n");
      printtostring(s,"\t[\"useampspec\"] [\"verboseout\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-difffluxtomag",14) && strlen(c) == 14))
    {
      printtostring(s,"-difffluxtomag <\"var\" mcvar | \"expr\" mcexpr | mag_constant> <\"var\" offvar | \"expr\" offexpr | offset> [\"magcolumn\" col]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-drwfit",7) && strlen(c) == 7))
    {
      printtostring(s,"-drwfit [\"mean\" <\"fit\" | \"fix\" <\"var\" varname | \"expr\" exprstring | mu> | \"subtract\">]\n");
      printtostring(s,"\t[\"sigma0\" <\"var\" varname | \"expr\" exprstring | sigma0>]\n");
      printtostring(s,"\t[\"tau0\"   <\"var\" varname | \"expr\" exprstring | tau0>]\n");
      printtostring(s,"\t[\"mean0\"  <\"var\" varname | \"expr\" exprstring | mean0>]\n");
      printtostring(s,"\t[\"save\" outdir]\n");
      printtostring(s,"\t[\"correctlc\" <\"smoothed\" | \"forecast\">]\n");
      printtostring(s,"\t[\"modelvar\"  <\"smoothed\" | \"forecast\"> modelvarname]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-ensemblerescalesig",19) && strlen(c) == 19))
    {
      printtostring(s,"-ensemblerescalesig sigclip [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-expr")))
    {
      printtostring(s,"-expr [\"listvar\" | \"scalar\" | \"const\"] var\"=\"expression [\"outputcolumn\"]\n");
      commandfound = 1;
    }
#ifdef _HAVE_GSL
  if(c == NULL || !strcmp(c,"-FFT"))
    {
      printtostring(s,"-FFT input_real_var input_imag_var output_real_var output_imag_var\n");
      commandfound = 1;
    }
#endif
  if(c == NULL || (!strncmp(c,"-findblends",11) && strlen(c) == 11))
    {
      printtostring(s,"-findblends matchrad [\"radec\"]\n");
      printtostring(s,"\t[\"xycol\" xcol ycol]\n");
      printtostring(s,"\t<\"fix\" period | \"list\" [\"column\" col]\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>>\n");
      printtostring(s,"\t[\"starlist\" starlistfile] [\"zeromag\" zeromagval] [\"nofluxconvert\"]\n");
      printtostring(s,"\t[\"Nharm\" Nharm] [\"omatches\" outputmatchfile]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-fluxtomag",10) && strlen(c) == 10))
    {
      printtostring(s,"-fluxtomag <\"var\" mcvar | \"expr\" mcexpr | mag_constant> <\"var\" offvar | \"expr\" offexpr | offset>\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-GetLSAmpThresh",15) && strlen(c) == 15))
    {
      printtostring(s,"-GetLSAmpThresh <\"ls\" | \"list\" [\"column\" col]> minp thresh\n");
      printtostring(s,"\t<\"harm\" Nharm Nsubharm | \"file\" listfile> [\"noGLS\"]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-if")) || (!strcmp(c,"-elif")) ||
     (!strcmp(c,"-else")) || (!strcmp(c,"-fi")))
    {
      printtostring(s,"-if <expression> [-command1 ... -commandN]\n");
      printtostring(s,"\t[-elif <expression> [-command1 ... -commandN]]\n");
      printtostring(s,"\t...\n");
      printtostring(s,"\t[-elif <expression> [-command1 ... -commandN]]\n");
      printtostring(s,"\t[-else [-command1 ... -commandN]]\n");
      printtostring(s,"\t-fi\n");
      commandfound=1;
    }
#ifdef _HAVE_GSL
  if(c == NULL || !strcmp(c,"-IFFT"))
    {
      printtostring(s,"-IFFT input_real_var input_imag_var output_real_var output_imag_var\n");
      commandfound = 1;
    }
#endif
  if(c == NULL || (!strncmp(c,"-Injectharm",11) && strlen(c) == 11))
    {
      printtostring(s,"-Injectharm <\"list\" [\"column\" col] | \"fix\" per\n");
      printtostring(s,"\t| \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t| \"rand\" <\"var\" v | \"expr\" e | minp> <\"var\" v | \"expr\" e | maxp>\n");
      printtostring(s,"\t| \"logrand\" <\"var\" v | \"expr\" e | minp> <\"var\" v | \"expr\" e | maxp>\n");
      printtostring(s,"\t| \"randfreq\" <\"var\" v | \"expr\" e | minf> <\"var\" v | \"expr\" e | maxf>\n");
      printtostring(s,"\t| \"lograndfreq\" <\"var\" v | \"expr\" e | minf> <\"var\" v | \"expr\" e | maxf>>\n");
      printtostring(s,"\tNharm (<\"amplist\" [\"column\" col]\n");
      printtostring(s,"\t| \"ampfix\" amp | \"ampvar\" varname | \"ampexpr\" expression\n");
      printtostring(s,"\t| \"amprand\" minamp maxamp \n");
      printtostring(s,"\t| \"amplogrand\" minamp maxamp> [\"amprel\"]\n");
      printtostring(s,"\t<\"phaselist\" [\"column\" col]\n");
      printtostring(s,"\t| \"phasefix\" phase | \"phasevar\" varname | \"phaseexpr\" expression\n");
      printtostring(s,"\t| \"phaserand\"> [\"phaserel\"])0...Nharm Nsubharm\n");
      printtostring(s,"\t(<\"amplist\" [\"column\" col] | \"ampfix\" amp\n");
      printtostring(s,"\t| \"ampvar\" varname | \"ampexpr\" expression\n");
      printtostring(s,"\t| \"amprand\" minamp maxamp \n");
      printtostring(s,"\t| \"amplogrand\" minamp maxamp> [\"amprel\"]\n");
      printtostring(s,"\t<\"phaselist\" [\"column\" col]\n");
      printtostring(s,"\t| \"phasefix\" phase | \"phasevar\" varname | \"phaseexpr\" expression\n");
      printtostring(s,"\t| \"phaserand\"> [\"phaserel\"])1...Nsubharm\n\tomodel [modeloutdir]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-Injecttransit",14) && strlen(c) == 14))
    {
      printtostring(s,"-Injecttransit <\"Plist\" [\"column\" col] | \"Pfix\" per\n");
      printtostring(s,"\t\t| \"Pvar\" varname | \"Pexpr\" expr\n");
      printtostring(s,"\t\t| \"Prand\" <\"var\" v | \"expr\" e | minp> <\"var\" v | \"expr\" e | maxp>\n");
      printtostring(s,"\t\t| \"Plogrand\" <\"var\" v | \"expr\" e | minp> <\"var\" v | \"expr\" e | maxp>\n");
      printtostring(s,"\t\t| \"randfreq\" <\"var\" v | \"expr\" e | minf> <\"var\" v | \"expr\" e | maxf>\n");
      printtostring(s,"\t\t| \"lograndfreq\" <\"var\" v | \"expr\" e | minf> <\"var\" v | \"expr\" e | maxf>>\n");
      printtostring(s,"\t<\"Rplist\" [\"column\" col] | \"Rpfix\" Rp | \"Rpvar\" varname | \"Rpexpr\" expr\n");
      printtostring(s,"\t\t| \"Rprand\" <\"var\" v | \"expr\" e | minRp> <\"var\" v | \"expr\" e | maxRp>\n");
      printtostring(s,"\t\t| \"Rplogrand\" <\"var\" v | \"expr\" e | minRp> <\"var\" v | \"expr\" e | maxRp>>\n");
      printtostring(s,"\t<\"Mplist\" [\"column\" col] | \"Mpfix\" Mp | \"Mpvar\" varname | \"Mpexpr\" expr\n");
      printtostring(s,"\t\t| \"Mprand\" <\"var\" v | \"expr\" e | minMp> <\"var\" v | \"expr\" e | maxMp>\n");
      printtostring(s,"\t\t| \"Mplogrand\" <\"var\" v | \"expr\" e | minMp> <\"var\" v | \"expr\" e | maxMp>>\n");
      printtostring(s,"\t<\"phaselist\" [\"column\" col] | \"phasefix\" phase\n");
      printtostring(s,"\t\t| \"phasevar\" varname | \"phasexpr\" expr | \"phaserand>\n");
      printtostring(s,"\t<\"sinilist\" [\"column\" col] | \"sinifix\" sin_i\n");
      printtostring(s,"\t\t| \"sinivar\" varname | \"siniexpr\" expr | \"sinirand\">\n");
      printtostring(s,"\t<\"eomega\" <\"elist\" [\"column\" col] | \"efix\" e | \"evar\" varname | \"eexpr\" expr | \"erand\">\n");
      printtostring(s,"\t\t<\"olist\" [\"column\" col] | \"ofix\" omega | \"ovar\" varname | \"oexpr\" expr | \"orand\">\n");
      printtostring(s,"\t| \"hk\" <\"hlist\" [\"column\" col] | \"hfix\" h | \"hvar\" varname | \"hexpr\" expr | \"hrand\">\n");
      printtostring(s,"\t\t<\"klist\" [\"column\" col] | \"kfix\" k | \"kvar\" varname | \"kexpr\" expr | \"krand\">>\n");      
      printtostring(s,"\t<\"Mstarlist\" [\"column\" col] | \"Mstarfix\" Mstar | \"Mstarvar\" varname | \"Mstarexpr\" expr>\n");
      printtostring(s,"\t<\"Rstarlist\" [\"column\" col] | \"Rstarfix\" Rstar | \"Rstarvar\" varname | \"Rstarexpr\" expr>\n");
      printtostring(s,"\t<\"quad\" | \"nonlin\"> <\"ldlist\" [\"column\" col]\n");
      printtostring(s,"\t| \"ldfix\" ld1 ... ldn | \"ldvar\" ld1 ... ldn | \"ldexpr\" ld1 ... ldn>\n");
      printtostring(s,"\t[\"dilute\" <\"list\" [\"column\" col] | \"fix\" dilute | \"expr\" dilutexpr>]\n");
      printtostring(s,"\t omodel [modeloutdir]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-Jstet",6) && strlen(c) == 6))
    {
      printtostring(s,"-Jstet timescale <\"skipnormalize\" | dates> [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || !strcmp(c,"-harmonicfilter")
     || (!strncmp(c,"-Killharm",9) && strlen(c) == 9))
    {
      printtostring(s,"-harmonicfilter <\"aov\" | \"ls\" | \"both\" | \"injectharm\" \n");
      printtostring(s,"\t| \"fix\" Nper <\"var\" v | \"expr\" e | per1> ... <\"var\" v | \"expr\" e | perN>\n");
      printtostring(s,"\t| \"list\" Nper [\"column\" col1]> Nharm Nsubharm\n");
      printtostring(s,"\tomodel [model_outdir] [\"fitonly\"]\n");
      printtostring(s,"\t[\"outampphase\" | \"outampradphase\" | \"outRphi\" | \"outRradphi\"]\n");
      printtostring(s,"\t[\"clip\" <\"var\" cvar | \"expr\" cexpr | val>]\n");
      printtostring(s,"\t(-Killharm is accepted as a synonym for -harmonicfilter;\n");
      printtostring(s,"\t the output-column prefix follows the invoking token.)\n");
      commandfound = 1;
    }
  if(c == NULL || !strcmp(c,"-fourierfilter"))
    {
      printtostring(s,"-fourierfilter\n");
      printtostring(s,"\t<\"full\" |\n");
      printtostring(s,"\t \"highpass\" \"minfreq\" <\"var\" v | \"expr\" e | \"fix\" value | \"fixcolumn\" <colname|colnum> | \"list\" [\"column\" col]> |\n");
      printtostring(s,"\t \"lowpass\"  \"maxfreq\" <...> |\n");
      printtostring(s,"\t \"bandpass\" \"minfreq\" <...> \"maxfreq\" <...> |\n");
      printtostring(s,"\t \"bandcut\"  \"minfreq\" <...> \"maxfreq\" <...>>\n");
      printtostring(s,"\t[\"filterexpr\" expr [\"freqvar\" name]]\n");
      printtostring(s,"\t[\"fullspec\"] [\"forcefft\"]\n");
      printtostring(s,"\t[\"taper\" <\"linear\"|\"cosine\"|\"blackman\"|\"kaiser\">\n");
      printtostring(s,"\t        \"deltafreq\" <value> [\"beta\" <value>]]\n");
      printtostring(s,"\t[\"resample\" <\"delmin\"|\"fix\" val|\"var\" name|\"expr\" e>\n");
      printtostring(s,"\t            [\"gapbreak\" <\"fix\" v|\"expr\" e|\"frac_min_sep\" v|\n");
      printtostring(s,"\t                         \"frac_med_sep\" v|\"percentile_sep\" v>]]\n");
      printtostring(s,"\t[\"padmode\" <\"wrap\"|\"reflect\"|\"zero\"> [\"padfrac\" val]]\n");
      printtostring(s,"\t[\"ofourier\" outdir [\"nameformat\" fmt]]\n");
      printtostring(s,"\t[\"nowarn\"]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-linfit")))
    {
      printtostring(s,
		    "-linfit function paramlist [\"modelvar\" varname]\n");
      printtostring(s,
		    "\t[\"reject\" <\"var\" scvar | \"expr\" scexpr | sigclip> [\"useMAD\"] [\"iter\" [\"fixednum\" number]]]\n");
      printtostring(s,
		    "\t[\"correctlc\"]\n");
      printtostring(s,
		    "\t[\"omodel\" model_outdir [\"format\" nameformat]]\n");
      printtostring(s,
		    "\t[\"fitmask\" maskvar]\n");
      commandfound=1;
    }
  if(c == NULL || (!strncmp(c,"-LS",3) && strlen(c) == 3))
    {
      printtostring(s,
		    "-LS <\"var\" minpvar | \"expr\" minpexpr | minp>\n");
      printtostring(s,"\t<\"var\" maxpvar | \"expr\" maxpexpr | maxp>\n");
      printtostring(s,"\t<\"var\" subsamplevar | \"expr\" subsampleexpr | subsample>\n");
      printtostring(s,"\tNpeaks operiodogram [outdir] [\"noGLS\"] [\"whiten\"]\n");
      printtostring(s,
		    "\t[\"clip\" clip clipiter] [\"fixperiodSNR\" <\"aov\" | \"ls\" | \"injectharm\"\n");
      printtostring(s,
		    "\t\t| \"fix\" period | \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t| \"fixcolumn\" <colname | colnum>>]\n");
      printtostring(s,
		    "\t[\"bootstrap\" Nbootstrap] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-magtoflux",10) && strlen(c) == 10))
    {
      printtostring(s,"-magtoflux <\"normalize\" | <\"var\" mcvar | \"expr\" mcexpr | mag_constant>>\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-MandelAgolTransit",18) && strlen(c) == 18))
    {
      printtostring(s,"-MandelAgolTransit <bls | blsfixper\n");
      printtostring(s,"\t\t| <\"var\" v | \"expr\" e | P0> <\"var\" v | \"expr\" e | T00>\n");
      printtostring(s,"\t\t  <\"var\" v | \"expr\" e | r0> <\"var\" v | \"expr\" e | a0>\n");
      printtostring(s,"\t\t  <\"i\" <\"var\" v | \"expr\" e | inclination> | \"b\" <\"var\" v | \"expr\" e | bimpact>>\n");
      printtostring(s,"\t\t  <\"var\" v | \"expr\" e | e0> <\"var\" v | \"expr\" e | omega0>\n");
      printtostring(s,"\t\t  <\"var\" v | \"expr\" e | mconst0>>\n");
      printtostring(s,"\t<\"quad\" | \"nonlin\"> <\"var\" v | \"expr\" e | ldcoeff1_0>\n");
      printtostring(s,"\t\t... <\"var\" v | \"expr\" e | ldcoeffn_0> fitephem\n");
      printtostring(s,"\tfitr fita fitinclterm fite fitomega fitmconst fitldcoeff1 ... fitldcoeffn\n");
      printtostring(s,"\tfitRV [RVinputfile RVmodeloutfile <\"var\" v | \"expr\" e | K0> <\"var\" v | \"expr\" e | gamma0> fitK fitgamma]\n");
      printtostring(s,"\tcorrectlc omodel [model_outdir] [\"modelvar\" var]\n");
      printtostring(s,"\t[\"ophcurve\" curve_outdir phmin phmax phstep]\n");
      printtostring(s,"\t[\"ojdcurve\" curve_outdir jdstep]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-matchedfilter",14) && strlen(c) == 14))
    {
      printtostring(s,"-matchedfilter \"template\"\n");
      printtostring(s,"\t<\"exp\"       <\"var\" v | \"expr\" e | tau>\n");
      printtostring(s,"\t | \"doubleexp\" <\"var\" v | \"expr\" e | tau_rise>\n");
      printtostring(s,"\t\t      <\"var\" v | \"expr\" e | tau_decay>\n");
      printtostring(s,"\t | \"flare\"     <\"var\" v | \"expr\" e | tfwhm>\n");
      printtostring(s,"\t | \"gauss\"     <\"var\" v | \"expr\" e | sigma>\n");
      printtostring(s,"\t | \"box\"       <\"var\" v | \"expr\" e | width>\n");
      printtostring(s,"\t | \"triangle\"  <\"var\" v | \"expr\" e | width>\n");
      printtostring(s,"\t | \"trap\"      <\"var\" v | \"expr\" e | rise>\n");
      printtostring(s,"\t\t      <\"var\" v | \"expr\" e | flat>\n");
      printtostring(s,"\t\t      <\"var\" v | \"expr\" e | fall>\n");
      printtostring(s,"\t | \"file\"      template_file\n");
      printtostring(s,"\t | \"expr\"      [\"varname\" name] \"<expression>\">\n");
      printtostring(s,"\t<\"var\" v | \"expr\" e | support_halfwidth>\n");
      printtostring(s,"\t\"mode\" <\"window\" | \"nfft\">\n");
      printtostring(s,"\t\"signs\" <\"both\" | \"positive\" | \"negative\">\n");
      printtostring(s,"\tNpeaks omatchfile [outdir]\n");
      printtostring(s,"\t[\"min_separation\" <\"var\" v | \"expr\" e | sep>]\n");
      printtostring(s,"\t[\"whiten\"]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || !strcmp(c,"-match"))
    {
      printtostring(s,"-match <\"file\" filename | \"inlist\" inlistcolumn>\n");
      printtostring(s,"\t[\"opencommand\" command] [\"skipnum\" Nskip]\n");
      printtostring(s,"\t[\"skipchar\" <skipchar1[,skipchar2,...]>] [\"delimiter\" delimiter]\n");
      printtostring(s,"\t<\"matchcolumn\" <varname:colnum | colnum>>\n");
      printtostring(s,"\t<\"addcolumns\" varname1:colnum1[:coltype1[:colformat1]]\n");
      printtostring(s,"\t\t[,varname2:colnum2[:coltype2[:colformat2]],...]>\n");
      printtostring(s,"\t<\"cullmissing\" | \"nanmissing\" | \"missingval\" value>\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-medianfilter",13) && strlen(c) == 13))
    {
      printtostring(s,"-medianfilter <\"var\" tvar | \"expr\" texpr | time> [\"average\" | \"weightedaverage\"] [\"replace\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-microlens",10) && strlen(c) == 10))
    {
      printtostring(s,
		    "-microlens\n");
      printtostring(s,
		    "\t[\"f0\"\n");
      printtostring(s,
		    "\t\t[\"fix\" fixval | \"var\" varname | \"expr\" expression\n");
      printtostring(s,
		    "\t\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t\t| \"auto\"]\n");
      printtostring(s,
		    "\t\t[\"step\" initialstepsize] [\"novary\"]]\n");
      printtostring(s,
		    "\t[\"f1\"\n");
      printtostring(s,
		    "\t\t[\"fix\" fixval | \"var\" varname | \"expr\" expression\n");
      printtostring(s,
		    "\t\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t\t| \"auto\"]\n");
      printtostring(s,
		    "\t\t[\"step\" initialstepsize] [\"novary\"]]\n");
      printtostring(s,
		    "\t[\"u0\"\n");
      printtostring(s,
		    "\t\t[\"fix\" fixval | \"var\" varname | \"expr\" expression\n");
      printtostring(s,
		    "\t\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t\t| \"auto\"]\n");
      printtostring(s,
		    "\t\t[\"step\" initialstepsize] [\"novary\"]]\n");
      printtostring(s,
		    "\t[\"t0\"\n");
      printtostring(s,
		    "\t\t[\"fix\" fixval | \"var\" varname | \"expr\" expression\n");
      printtostring(s,
		    "\t\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t\t| \"auto\"]\n");
      printtostring(s,
		    "\t\t[\"step\" initialstepsize] [\"novary\"]]\n");
      printtostring(s,
		    "\t[\"tmax\"\n");
      printtostring(s,
		    "\t\t[\"fix\" fixval | \"var\" varname | \"expr\" expression\n");
      printtostring(s,
		    "\t\t\t| \"list\" [\"column\" col]\n");
      printtostring(s,
		    "\t\t\t| \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t\t| \"auto\"]\n");
      printtostring(s,
		    "\t\t[\"step\" initialstepsize] [\"novary\"]]\n");
      printtostring(s,
		    "\t[\"correctlc\"] [\"omodel\" outdir]\n\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-nonlinfit")))
    {
      printtostring(s,
		    "-nonlinfit function paramlist [\"linfit\" linfitparams]\n");
      printtostring(s,
		    "\t[\"errors\" error_expr]\n");
      printtostring(s,
		    "\t[\"covariance\"\n");
      printtostring(s,
		    "\t\t<\"squareexp\" amp_var rho_var\n");
      printtostring(s,
		    "\t\t | \"exp\" amp_var rho_var\n");
      printtostring(s,
		    "\t\t | \"matern\" amp_var rho_var nu_var>]\n");
      printtostring(s,
		    "\t[\"priors\" priorlist] [\"constraints\" constraintlist]\n");
      printtostring(s,
		    "\t<\"amoeba\" [\"tolerance\" <\"var\" v | \"expr\" e | tol>] [\"maxsteps\" <\"var\" v | \"expr\" e | steps>]\n");
      printtostring(s,
		    "\t | \"mcmc\" [\"Naccept\" <\"var\" v | \"expr\" e | N> | \"Nlinkstotal\" <\"var\" v | \"expr\" e | N>]\n");
      printtostring(s,
		    "\t\t\t[\"fracburnin\" <\"var\" v | \"expr\" e | frac>] [\"eps\" <\"var\" v | \"expr\" e | eps>] [\"skipamoeba\"]\n");
      printtostring(s,
		    "\t\t\t[\"chainstats\" exprlist statslist]\n");
      printtostring(s,
		    "\t\t\t[\"maxmemstore\" maxmem]\n");
      printtostring(s,
		    "\t\t\t[\"outchains\" outdir [\"format\" format] [\"printevery\" N]] >\n");
      printtostring(s,
		    "\t[\"modelvar\" varname] [\"correctlc\"]\n");
      printtostring(s,
		    "\t[\"omodel\" model_outdir [\"format\" nameformat]]\n");
      commandfound=1;
    }
  if(c == NULL || (!strncmp(c,"-o",2) && strlen(c) == 2))
    {
      printtostring(s,"-o <outdir | outname>\n");
      printtostring(s,"\t[\"nameformat\" formatstring | \"namecommand\" command\n");
      printtostring(s,"\t\t| \"namefromlist\" [\"column\" col]\n");
      printtostring(s,"\t\t| \"changesuffix\" oldsuffix newsuffix]\n");
      printtostring(s,"\t[\"columnformat\" formatstring | \"allcols\"]\n");
      printtostring(s,"\t[\"delimiter\" delimchar]\n");
      printtostring(s,"\t[\"fits\"] [\"copyheader\"] [\"logcommandline\"]\n");
      printtostring(s,"\t[\"noclobber\"] [\"gzip\" | \"bzip2\"]\n");
      printtostring(s,"\t[\"forceoutdirmode\"] [\"capture\" | \"capture_id\" id]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-percentileratios",17) && strlen(c) == 17))
    {
      printtostring(s,"-percentileratios [\"percentilepairs\" p1:q1,p2:q2,...,pN:qN] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || ((!strncmp(c,"-Phase",6) || !strncmp(c,"-phase",6)) && strlen(c) == 6))
    {
      printtostring(s,
		    "-Phase <\"aov\" | \"ls\" | \"bls\" | \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t| \"list\" [\"column\" col] | \"fix\" period\n");
      printtostring(s,
		    "\t\t| \"var\" varname | \"expr\" expression>\n");
      printtostring(s,
		    "\t[\"T0\" <\"bls\" phaseTc | \"fixcolumn\" <colname | colnum>\n");
      printtostring(s,
		    "\t\t| \"list\" [\"column\" col] | \"fix\" T0\n");
      printtostring(s,
		    "\t\t| \"var\" varname | \"expr\" expression>]\n");
      printtostring(s,
		    "\t[\"phasevar\" var] [\"startphase\" startphase]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-print")))
    {
      printtostring(s,
		    "-print var1[,var2,var3...] [\"columnnames\" col1[,col2,col3...]]\n");
      printtostring(s,
		    "\t[\"format\" fmt1[,fmt2,fmt3...]]\n");
      commandfound = 1;
    }
#ifdef _HAVE_PYTHON
  if(c == NULL || (!strcmp(c,"-python")))
    {
      printtostring(s,
		    "-python <\"fromfile\" commandfile | commandstring>\n");
      printtostring(s,
		    "\t[\"init\" <\"file\" initializationfile | initializationstring>\n");
      printtostring(s,
		    "\t\t| \"continueprocess\" prior_python_command_number]\n");
      printtostring(s,
		    "\t[\"vars\" variablelist\n");
      printtostring(s,
		    "\t\t| [\"invars\" inputvariablelist] [\"outvars\" outputvariablelist]]\n");
      printtostring(s,
		    "\t[\"outputcolumns\" variablelist] [\"process_all_lcs\"]\n");
      printtostring(s,
		    "\t[\"skipfail\"]\n");
      commandfound = 1;
    }
#endif
#ifdef _HAVE_R
  if(c == NULL || (!strcmp(c,"-R")))
    {
      printtostring(s,
		    "-R <\"fromfile\" commandfile | commandstring>\n");
      printtostring(s,
		    "\t[\"init\" <\"file\" initializationfile | initializationstring>\n");
      printtostring(s,
		    "\t\t| \"continueprocess\" prior_R_command_number]\n");
      printtostring(s,
		    "\t[\"vars\" variablelist\n");
      printtostring(s,
		    "\t\t| [\"invars\" inputvariablelist] [\"outvars\" outputvariablelist]]\n");
      printtostring(s,
		    "\t[\"outputcolumns\" variablelist] [\"process_all_lcs\"]\n");
      printtostring(s,
		    "\t[\"verbose\"]\n");
      commandfound = 1;
    }
#endif
  if(c == NULL || (!strcmp(c,"-resample")))
    {
      printtostring(s,
		    "-resample\n");
      printtostring(s,
		    "\t<\"nearest\" |\n");
      printtostring(s,
                    "\t  \"linear\"  |\n");
      printtostring(s,
                    "\t  \"spline\"  [\"left\" yp1] [\"right\" ypn] |\n");
      printtostring(s,
                    "\t  \"splinemonotonic\" |\n");
      printtostring(s,
                    "\t  \"bspline\" [\"nbreaks\" nbreaks] [\"order\" order] >\n");
      printtostring(s,
		    "\t[\"file\" <\"fix\" times_file [\"column\" time_column] |\n");
      printtostring(s,
                    "\t\t\"list\" [\"listcolumn\" col] [\"tcolumn\" time_column] > |\n");
      printtostring(s,
                    "\t[\"tstart\" <\"fix\" tstart | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,
		    "\t\t\"list\" [\"column\" col] | \"expr\" expression > ]\n");
      printtostring(s,
                    "\t[\"tstop\" <\"fix\" tstop | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,
                    "\t\t\"list\" [\"column\" col] | \"expr\" expression > ]\n");
      printtostring(s,
                    "\t[[\"delt\" <\"fix\" delt | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,
                    "\t\t\"list\" [\"column\" col] | \"expr\" expression > ]\n");
      printtostring(s,
                    "\t | [\"Npoints\" <\"fix\" Np | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,
                    "\t\t\"list\" [\"column\" col] | \"expr\" expression > ]]]\n");
      printtostring(s,
		    "\t[\"gaps\" \n");
      printtostring(s,
		    "\t\t<\"fix\" time_sep | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,
		    "\t\t\t\"list\" [\"column\" col] | \"expr\" expression |\n");
      printtostring(s,
		    "\t\t\t\"frac_min_sep\" val | \"frac_med_sep\" val | \"percentile_sep\" val>\n");
      printtostring(s,
		    "\t\t<\"nearest\" |\n");
      printtostring(s,
                    "\t\t  \"linear\"  |\n");
      printtostring(s,
                    "\t\t  \"spline\"  [\"left\" yp1] [\"right\" ypn] |\n");
      printtostring(s,
                    "\t\t  \"splinemonotonic\" |\n");
      printtostring(s,
                    "\t\t  \"bspline\" [\"nbreaks\" nbreaks] [\"order\" order] >]\n");
      printtostring(s,
		    "\t[\"extrap\" \n");
      printtostring(s,
		    "\t\t<\"nearest\" |\n");
      printtostring(s,
                    "\t\t  \"linear\"  |\n");
      printtostring(s,
                    "\t\t  \"spline\"  [\"left\" yp1] [\"right\" ypn] |\n");
      printtostring(s,
                    "\t\t  \"splinemonotonic\" |\n");
      printtostring(s,
                    "\t\t  \"bspline\" [\"nbreaks\" nbreaks] [\"order\" order] >]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-rescalesig",11) && strlen(c) == 11))
    {
      printtostring(s,"-rescalesig [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-restorelc",10) && strlen(c) == 10))
    {
      printtostring(s,"-restorelc savenumber [\"vars\" var1,var2,...]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-restricttimes")))
    {
      printtostring(s,"-restricttimes [\"exclude\"]\n");
      printtostring(s,"\t< \"JDrange\" minJD maxJD |\n");
      printtostring(s,"\t  \"JDrangebylc\"\n");
      printtostring(s,"\t\t<\"fix\" minJD | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,"\t\t \"expr\" expression>\n");
      printtostring(s,"\t\t<\"fix\" maxJD | \"list\" [\"column\" col] | \"fixcolumn\" <colname | colnum> |\n");
      printtostring(s,"\t\t \"expr\" expression> |\n");
      printtostring(s,"\t  \"JDlist\" JDfilename | \n");
      printtostring(s,"\t  \"imagelist\" imagefilename | \n");
      printtostring(s,"\t  \"expr\" expression>\n");
      printtostring(s,"\t[\"markrestrict\" markvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-restoretimes")))
    {
      printtostring(s,"-restoretimes prior_restricttimes_command\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-rms",4) && strlen(c) == 4))
    {
      printtostring(s,"-rms [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-rmsbin",7) && strlen(c) == 7))
    {
      printtostring(s,"-rmsbin Nbin bintime1...bintimeN [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-runlength",10) && strlen(c) == 10))
    {
      printtostring(s,"-runlength [\"k\" <\"var\" varname | \"expr\" exprstring | k>]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-savelc",7) && strlen(c) == 7))
    {
      printtostring(s,"-savelc\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-SoftenedTransit",16) && strlen(c) == 16))
    {
      printtostring(s,"-SoftenedTransit <bls | blsfixper | P0 T00 eta0 delta0 mconst0 cval0>\n");
      printtostring(s,"\tfitephem fiteta fitcval fitdelta fitmconst correctlc\n");
      printtostring(s,"\tomodel [model_outdir] fit_harm [<\"aov\" | \"ls\" | \"bls\" \n");
      printtostring(s,"\t| \"list\" [\"column\" col] | \"fix\" Pharm> nharm nsubharm]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-slopestats",11) && strlen(c) == 11))
    {
      printtostring(s,"-slopestats [\"bintime\" B1,B2,...,Bk] [\"binshift\" binshift]\n");
      printtostring(s,"\t[\"threshold\" T1,T2,...,Tj] [\"maxgap\" maxgap]\n");
      printtostring(s,"\t[\"useMAD\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-sortlc")))
    {
      printtostring(s,"-sortlc [\"var\" varname] [\"reverse\"]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-Starspot",9) && strlen(c) == 9))
    {
      printtostring(s,"-Starspot\n");
      printtostring(s,
		    "\t<aov | ls | list [\"column\" col] | \"fix\" period\n");
      printtostring(s,"\t\t| \"var\" varname | \"expr\" expression\n");
      printtostring(s,"\t\t| \"fixcolumn\" <colname | colnum>>\n");
      printtostring(s,"\t<\"var\" v | \"expr\" e | a0> <\"var\" v | \"expr\" e | b0>\n");
      printtostring(s,"\t<\"var\" v | \"expr\" e | alpha0> <\"var\" v | \"expr\" e | i0>\n");
      printtostring(s,"\t<\"var\" v | \"expr\" e | chi0> <\"var\" v | \"expr\" e | psi00>\n");
      printtostring(s,"\t<\"var\" v | \"expr\" e | mconst0> fitP fita fitb\n");
      printtostring(s,"\tfitalpha fiti fitchi fitpsi fitmconst correctlc omodel [model_outdir]\n");
      commandfound = 1;
    }
  if(c == NULL || !strcmp(c,"-stats"))
    {
      printtostring(s,"-stats var1,var2,... stats1,stats2,... [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-structurefunction",18) && strlen(c) == 18))
    {
      printtostring(s,"-structurefunction \"bins\" <\"log\" Nbins | \"linear\" Nbins | \"edges\" e1,e2,...,en>\n");
      printtostring(s,"\t[\"lagrange\" <\"var\" varname | \"expr\" exprstring | lagmin>\n");
      printtostring(s,"\t            <\"var\" varname | \"expr\" exprstring | lagmax>]\n");
      printtostring(s,"\t[\"estimator\" <\"squared\" | \"mad\">]\n");
      printtostring(s,"\t[\"fitDRW\" [\"sigma0\" <\"var\" varname | \"expr\" exprstring | sigma0>]\n");
      printtostring(s,"\t          [\"tau0\"   <\"var\" varname | \"expr\" exprstring | tau0>]]\n");
      printtostring(s,"\t[\"reportsfvalsintable\" e1,e2,...,en]\n");
      printtostring(s,"\t[\"save\" outdir]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-SYSREM",7) && strlen(c) == 7))
    {
      printtostring(s,"-SYSREM Ninput_color [\"column\" col1] Ninput_airmass initial_airmass_file\n");
      printtostring(s,"\tssima_clip1 sigma_clip2 saturation correctlc omodel [model_outdir]\n");
      printtostring(s,"\totrends [trend_outfile] useweights\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-TFA",4) && strlen(c) == 4))
    {
      printtostring(s,"-TFA trendlist [\"readformat\" Nskip jdcol magcol]\n");
      printtostring(s,"\t[\"trend_coeff_priors\" trend_coeff_prior_file\n");
      printtostring(s,"\t\t[\"use_lc_errors\" | \"weight_by_template_stddev\"]]\n");
      printtostring(s,"\tdates_file pixelsep [\"xycol\" xcol ycol]\n");
      printtostring(s,"\tcorrectlc ocoeff [coeff_outdir] omodel [model_outdir]\n");
      printtostring(s,"\t[\"clip\" sigclipfactor [\"usemedian\"] [\"useMAD\"]]\n");
      printtostring(s,"\t[\"fitmask\" maskvar] [\"outfitmask\" outmaskvar]\n");
      printtostring(s,"\t[\"refmag\" <value | \"var\" varname | \"expr\" expression>\n");
      printtostring(s,"\t\t[\"usemedian\"]]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-TFA_SR",7) && strlen(c) == 7))
    {
      printtostring(s,"-TFA_SR trendlist [\"readformat\" Nskip jdcol magcol] dates_file\n");
      printtostring(s,"\t[\"decorr\" iterativeflag Nlcterms lccolumn1 lcorder1 ...] pixelsep\n");
      printtostring(s,"\t[\"xycol\" colx coly]\n");
      printtostring(s,"\tcorrectlc ocoeff [coeff_outdir] omodel [model_outdir] dotfafirst\n");
      printtostring(s,"\ttfathresh maxiter <\"bin\" nbins [\"period\" <\"aov\" | \"ls\" \n");
      printtostring(s,"\t| \"bls\" | \"list\" [\"column\" col] | \"fix\" period>]\n");
      printtostring(s,"\t| \"signal\" filename\n");
      printtostring(s,"\t| \"harm\" Nharm Nsubharm [\"period\" <\"aov\" | \"ls\" \n");
      printtostring(s,"\t| \"bls\" | \"list\" [\"column\" col] | \"fix\" period>]>\n");
      printtostring(s,"\t[\"clip\" sigclipfactor [\"usemedian\"] [\"useMAD\"]]\n");
      printtostring(s,"\t[\"fitmask\" maskvar] [\"outfitmask\" outmaskvar]\n");
      printtostring(s,"\t[\"refmag\" <value | \"var\" varname | \"expr\" expression>\n");
      printtostring(s,"\t\t[\"usemedian\"]]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strncmp(c,"-vonNeumann",11) && strlen(c) == 11))
    {
      printtostring(s,"-vonNeumann [\"weighted\"] [\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  if(c == NULL || (!strcmp(c,"-wwz")))
    {
      printtostring(s,"-wwz <\"maxfreq\" <\"auto\" | \"var\" v | \"expr\" e | maxfreq>>\n");
      printtostring(s,"\t<\"freqsamp\" <\"var\" v | \"expr\" e | freqsamp>>\n");
      printtostring(s,"\t<\"tau0\" <\"auto\" | \"var\" v | \"expr\" e | tau0>>\n");
      printtostring(s,"\t<\"tau1\" <\"auto\" | \"var\" v | \"expr\" e | tau1>>\n");
      printtostring(s,"\t<\"dtau\" <\"auto\" | \"var\" v | \"expr\" e | dtau>>\n");
      printtostring(s,"\t[\"c\" <\"var\" v | \"expr\" e | cval>]\n");
      printtostring(s,"\t[\"outfulltransform\" outdir");
#ifdef USECFITSIO
      printtostring(s," [\"fits\" | \"pm3d\"]");
#else
      printtostring(s," [\"pm3d\"]");
#endif
      printtostring(s," [\"format\" format]]\n");
      printtostring(s,"\t[\"outmaxtransform\" outdir [\"format\" format]]\n");
      printtostring(s,"\t[\"maskpoints\" maskvar]\n");
      commandfound = 1;
    }
  printtostring(s,"\n");
  return(commandfound);
}

void listcommands(char *c, ProgramData *p)
{
  OutText s;
  int val;
  s.s = NULL;
  s.space = 0;
  s.len_s = 0;
  s.Nchar_cur_line = 0;
  val = listcommands_noexit(c, p, &s);
  if(!val)
    vt_error2(ERR_HELP_BADCOMMAND,c);
  if(c != NULL)
    fprintf(stderr,"Command syntax:\n\n");
  if(s.s != NULL)
    {
      fprintf(stderr, "%s", s.s);
      free(s.s);
    }
    exit(ERR_USAGE);
}

void usage_common(OutText *s)
{
  char s2[MAXLEN];

  printtostring(s, "Usage: vartools <-i lcname ");
#ifdef _USEBINARY_LC
  printtostring(s, " [\"binary\"] ");
#endif
  printtostring(s, "| -l lclist [\"column\" [col | \"all\"]]");
#ifdef _USEBINARY_LC
  printtostring(s, " [\"binary\"]");
#endif
  printtostring(s, " [\"opencommand\" command]>\n");
  printtostring(s, "\t[-header] [-headeronly] [-tab] [-columnsuffix suffix]\n");
  printtostring(s, "\t[-readformat Nskip [\"stringid\" colstringid] [\"inpututc\" format]\n");
  printtostring(s, "\t\tcol_time col_mag col_sig]\n");
  printtostring(s, "\t[-inputlcformat var1:col1[:type1[:fmt1][,var2:col2[:vtype2[:fmt2]],...]]\n");
  printtostring(s, "\t\t[\"skipnum\" Nskip] [\"skipchar\" chars]\n");
  printtostring(s, "\t\t[\"delimiter\" delimiter]\n");
  printtostring(s, "\t[-inlistvars var1:col1[:vtype1[:fmt1][,var2:col2[:vtyp2[:fmt2]],....]]]\n");
  printtostring(s, "\t[-basename] [-readall] [-binaryperiodogram] [-jdtol jdtol] [-matchstringid]\n");
  printtostring(s, "\t[-nobuffer] [-help [\"all\" | commandname]] [-quiet] [-randseed seed]\n");
  printtostring(s, "\t[-bufferlines nlines] [-numbercolumns] [-listcommands [commandname]]\n");
  printtostring(s, "\t[-setlcname name]\n");
  printtostring(s, "\t[-redirectstats statsfile [\"append\"]] [-oneline]\n");
  printtostring(s, "\t[-startcommandnumber N] [-printallscalars]\n");
  printtostring(s, "\t[-example commandname] [-showinputlistformat]\n");
  printtostring(s, "\t");
    printtostring(s, "[-showinputlcformat] ");
    printtostring(s, "[-log-command-line] [-skipmissing] [-noskipempty]");
    printtostring(s, "\n");
  printtostring(s, "\t[-fitsdropnan]\n");
#ifdef PARALLEL
  printtostring(s, "\t[-parallel Nproc] [-functionlist]\n");
#endif
#ifdef DYNAMICLIB
  printtostring(s, "\t[-L libraryfile] [-F libraryfile] [-f functodefine]\n");
#endif
#ifdef VARTOOLS_VERSION
    printtostring(s, "\t[-version]\n");
#endif
  printtostring(s, "\tCommand1... CommandN\n\n");
}

void usage(char *argv)
{
  OutText s;
  char s2[MAXLEN];
  s.s = NULL;
  s.space = 0;
  s.len_s = 0;
  s.Nchar_cur_line = 0;

  usage_common(&s);
  printtostring(&s, "\tFor a list of commands type:\n");
  printtostring(&s, "\t\tvartools -listcommands\n\n");
  printtostring(&s, "\tTo view the syntax for a specific command type:\n");
  printtostring(&s, "\t\tvartools -listcommands $COMMANDNAME\n");
  printtostring(&s, "\tTo see the syntax for the -LS command, for example, type:\n");
  printtostring(&s, "\t\tvartools -listcommands -LS\n\n");
  printtostring(&s, "\tTo get detailed help type:\n");
  printtostring(&s, "\t\tvartools -help all\n\n");
  printtostring(&s, "\tFor help on a particular command or option type:\n");
  printtostring(&s, "\t\tvartools -help $COMMANDNAME\n");
  printtostring(&s, "\tTo see help on the -readformat option, for example, type:\n");
  printtostring(&s, "\t\tvartools -help -readformat\n\n");
  printtostring(&s, "\tTo see an example use for a particular command type:\n");
  printtostring(&s, "\t\tvartools -example $COMMANDNAME\n\n");
#ifdef VARTOOLS_VERSION
  sprintf(s2,"\tVARTOOLS version %s\n\n",VARTOOLS_VERSION);
  printtostring(&s, s2);
#endif
  fprintf(stderr, "%s", s.s);
  if(s.s != NULL)
    free(s.s);
  exit(ERR_USAGE);
}

void help(char *c, ProgramData *p)
{
  int CheckIfUserCommandHelpIsCalled(ProgramData *p, int all, char *argv);
  int commandfound = 0;
  int i, all;
  OutText s;
  char s2[MAXLEN];
  s.s = NULL;
  s.space = 0;
  s.len_s = 0;
  s.Nchar_cur_line = 0;

  if(c == NULL)
    usage(NULL);

  printtostring(&s,"\n");

  if(!strcmp(c,"all"))
    all = 1;
  else
    all = 0;

  if(all) {
    usage_common(&s);
#ifdef VARTOOLS_VERSION
    sprintf(s2,"VARTOOLS version %s\n\n", VARTOOLS_VERSION);
    printtostring(&s, s2);
#endif
    printtostring(&s, "This program provides tools for calculating variability/periodicity statistics of light curves as well as tools for modifying light curves. The program is run by issuing a sequence of commands to perform actions on light curves, each command is executed in turn with the resulting light curves passed to the next command. The results of each command are sent to stdout as an ascii table, or can be output to a file if the -redirectstats option is given. The program can execute on one light curve at a time, or on all light curves at once (for some commands all light curves must be operated on together).\n\n");
    commandfound = 1;
  }
  if(all == 1 || (!strncmp(c,"-i",2) && strlen(c) == 2) || (!strncmp(c,"-l",2) && strlen(c) == 2))
    {
      printtostring(&s,"<-i lcname ");
#ifdef _USEBINARY_LC
      printtostring(&s,"[\"binary\"] ");
#endif
      printtostring(&s,"| -l lclist [\"column\" [col | \"all\"]]");
      printtostring(&s," [\"combinelcs\" [\"delimiter\" delim] [\"lcnumvar\" varname]]");
#ifdef _USEBINARY_LC
      printtostring(&s," [\"binary\"]");
#endif
      printtostring(&s," [\"opencommand\" command]");
      printtostring(&s,">\n\n");
      printtostring(&s,"Either provide an individual light curve, or a list of light curves. If lcname or lclist is \"-\" then input will be taken from stdin. Some commands can only be used with lists. The list should contain a single light curve filename per line, by default in the first column. You can change the column of the file-list by giving the \"column\" keyword and specifying the column number. If the word \"all\" is used for the column number, then every white-space-separated string in the input list will be taken to be the name of a light curve file. Use this option if inputing the list of light curves on a single line. Note that additional columns may be necessary to specify, for example, the periods to use for pre-whitening or any other values required by some commands. The column cannot be set to \"all\" if anything other than the light curve file names are to be read from the list.\n\n");
      printtostring(&s,"When reading an input list, give the optional \"combinelcs\" keyword to read multiple light curve files into a single light curve within vartools. In this case the column in the input list giving the light curve names should, in each line, provide a comma-delimited list of light curve files to read-in and treat as a single light curve within vartools. Note that the light curve name that will be used within vartools for that line will be the name of the first file in the comma-delimited list. Use the \"delimiter\" keyword to change the delimiter, and the \"lcnumvar\" keyword to optionally specify the name of a variable that will store the input file index for each point in the combined light curve. Points from the first file will have an index value of 0, from the second will have an index value of 1 and so on. See the help for the -inlistvars option for associating other per-file values with the points in combined light curves.\n\n");
#ifdef _USEBINARY_LC
      printtostring(&s," Give the optional \"binary\" keyword to either command after the filename if the input light curves are in Penev's binary format. Note that light curves in binary fits format will be identified by the suffix .fits appearing in the filename, including the cfitsio-recognised compressed variants .fits.gz, .fits.fz, .fits.Z, and .fits.bz2.");
#endif
      printtostring(&s," Use the \"opencommand\" option to apply a shell command to each light curve file before reading it in. In this case 'command' is a string which is passed to the shell with instances of %s replaced by the filename as read in from the input list, and instances of %% replaced by %. The command will be executed by the shell (after substituting %s and %%) and the light curve will be read from the stdout of that command.");
      printtostring(&s,"\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-example",8) && strlen(c) == 8))
    {
      printtostring(&s,"-example <\"command\">\n\n");
      printtostring(&s,"Show an example usage of the specified command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-header",7) && strlen(c) == 7))
    {
      printtostring(&s,"-header\n\n");
      printtostring(&s,"Use this option to provide a one line header at the start of the output table.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-headeronly",11) && strlen(c) == 11))
    {
      printtostring(&s,"-headeronly\n\n");
      printtostring(&s,"Use this option to output the one line header and then quit without processing any light curves.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-columnsuffix"))
    {
      printtostring(&s,"-columnsuffix suffix\n\n");
      printtostring(&s,"Use this option to change the suffix that is appended to the output column headings for the next command that is called on the command-line. By default the command number is appended to the end of each column heading to ensure different column headings if the same command is called multiple times. The -columnsuffix option can be used to replace the command number with any string. If an empty string is supplied as the argument, then the suffix will be removed. Not that this option will only apply to the next command that is called, and needs to be called repeatedly to change the column suffix for subsequent commands. Also note that if the same command is called more than once with the same suffix, vartools will return an error indicating that a variable is defined more than once. All output column headings need to be unique, so a different suffix must be used for multiple calls to the same command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-showinputlistformat"))
    {
      printtostring(&s,"-showinputlistformat\n\n");
      printtostring(&s,"Print the expected format of the input light curve list and exit. This command was called \"inputlistformat\" in older versions of VARTOOLS.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-showinputlcformat"))
    {
      printtostring(&s,"-showinputlcformat\n\n");
      printtostring(&s,"Print the expected format of the input light curve(s) and exit.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-tab",4) && strlen(c) == 4))
    {
      printtostring(&s,"-tab\n\n");
      printtostring(&s,"Use this option to use a tab-delimited starbase format for the output table rather than the default space-delimited format.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-basename",9) && strlen(c) == 9))
    {
      printtostring(&s,"-basename\n\n");
      printtostring(&s,"Use this option to print only the basename of each light curve in the output table.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-readformat",11) && strlen(c) == 11))
    {
      printtostring(&s,"-readformat Nskip [\"stringid\" colstringid] [\"inpututc\" format] col_time col_mag col_sig\n\n");
      printtostring(&s,"This option is now deprecated, it is suggested to use the -inputlcformat option instead.\n\nUse this option to specify the format of the input light curves. Nskip is the number of lines to skip at the beginning of each file (this includes any lines that begin with '#' which are otherwise automatically ignored), the default value is 0. If you need to read in a column of strings from each light curve specify \"stringid\" and then the column, by default no column of strings is read in. The stringid column must be specified in this fashion, however, if the matchstringid option is set. If the keyword \"inpututc\" is given, then the input time is taken to be a string giving the UTC of the observation, this will be converted to JD on input. The user must specify the format of the UTC string, this is taken as a format string for a scanf command, with %Y parsed as the year, %M as the month, %D as the day, %h as the hour, %m as the minute, and %s as the second. Note that the year, month, day, hour, and minute will all be converted to integers while seconds are treated as floating point. For example, if the UTC in the light curve has the format 2011-05-18T04:08:03 one would give the format \"%Y-%M-%DT%h:%m:%s\". col_time, col_mag and col_sig are the columns that contain the time, magnitude and magnitude uncertainties (or differential flux and differential flux uncertainty if the light curve will be passed through the -difffluxtomag command), the default values are 1, 2 and 3. Use 0 to not read in a column, if col_time is set to 0 then input times will be set to the line number in the file (starting from 0), if col_mag is set to 0 all magnitudes are set to 0.0, if col_sig is set to 0 all uncertainties are set to 1.0 (use the \"-changeerror\" command to set the uncertainties to the RMS of each light curve). The time is assumed to be in days, though for most commands this is not important.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-functionlist")))
    {
      printtostring(&s,"-functionlist\n\n");
      printtostring(&s,"Show the list of supported functions, operators, constants, and special variables understood by the VARTOOLS analytic expression evaluator.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-inputlcformat")))
    {
      printtostring(&s, "-inputlcformat var1:col1[:type1:[fmt1]][,var2:col2[:type2:[fmt2]],...]\n");
      printtostring(&s, "\t[\"skipnum\" Nskip] [\"skipchar\" <skipchar1[,skipchar2,...]>]\n");
      printtostring(&s, "\t[\"delimiter\" delimiter]\n\n");
      printtostring(&s, "Use this option to specify the format of the input light curves. Provide a comma-separated list of variables to read-in. Here \"var1\", \"var2\" etc are symbolic names for each variable, these can be any alphanumeric strings, the first character should not be a number. The special variable names \"t\", \"mag\", \"err\" and \"id\" are used for the time, magnitude, magnitude uncertainty, and string image identifier (useful for matching observations from different light curves). Following the variable name, \"col1\", \"col2\", etc are the column numbers in the light curve file to read into the associated variables");
#ifdef USECFITSIO
      printtostring(&s, ", or they may be the column header names if the input light curves are in binary fits table format");
#endif
#ifdef _USEBINARY_LC
#ifndef USECFITSIO
      printtostring(&s, ", or they may be the column header names if the input light curves are in");
#else
      printtostring(&s, " or");
#endif
      printtostring(&s, " Penev's binary format");
#endif
#ifdef USECFITSIO
      printtostring(&s, ". If column header names are given, the column names must correspond to the same column numbers for all light curves processed in a single vartools call. The program will only determine the column numbers from the header of the first light curve processed, and will not check to make sure that subsequent light curves use the same columns");
#elif _USEBINARY_LC
      printtostring(&s, ". If column header names are given, the column names must correspond to the same column numbers for all light curves processed in a single vartools call. The program will only determine the column numbers from the header of the first light curve processed, and will not check to make sure that subsequent light curves use the same columns");
#endif
      printtostring(&s, ". If the column number is zero, then the variable will be created, but it will not be read-in from the light curve. Two additional optional control parameters are allowed. This includes the variable type (options are \"double\", \"float\", \"int\", \"long\", \"short\", \"string\", \"char\", or \"utc\"), and a scanf-type format string. The default type is \"double\" except for the variable \"id\" which has a default type of \"string\". Note that for the variables \"t\", \"mag\" and \"err\" the type must be \"double\" or \"utc\", while for \"id\" it must be \"string\". The variable type \"utc\" is a special type which is used to read-in a UTC date and immediately convert it into JD (stored as a double). In this case the user must provide the format of the UTC string, this is taken as a format string for a scanf command, with %Y parsed as the year, %M as the month, %D as the day, %h as the hour, %m as the minute, and %s as the second. Note that the year, month, day, hour, and minute will all be converted to integers while seconds are treated as floating point. For example, if the UTC in the light curve has the format 2011-05-18T04:08:03 one would give the format \"%Y-%M-%DT%h:%m:%s\". If the column number is set to 0, then one must specify the type, while the format will be used to indicate how to initialize the variable. In this case fmt should be an analytic expression which can include any previously defined variables as well as the special variable \"NR\" which is the integer record number of a point in the light curve (0 for the first observation, 1 for the second, etc.). See \"vartools -functionlist\" for a list of supported functions, constants and operators. For the special variables \"t\", \"mag\", and \"err\" if the column number is 0 it is not necessary to specify the type or format; the defaults are t=NR, mag=0, and err=1. The optional keywords \"skipnum\" and \"skipchar\" can be used to specify a number of lines to skip at the start of each light curve, and to change the comment character(s). Lines for which the first non-white-space character matches one of the comment characters will be skipped (the default is \"#\"). Multiple comment characters can be specified using a comma-separated list. Use the \"delimiter\" option to specify a character or string to use for delimiting between columns. The default is white space.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-inlistvars")))
    {
      printtostring(&s, "-inlistvars var1:col1[[:\"combinelc\"]:vtype1[:fmt1][,var2:col2[[:\"combinelc\"]:vtyp2[:fmt2]],....]]\n\n");
      printtostring(&s,"Use this option to read one or more variables from the input light curve list. Provide a comma-separated list of variables to read-in. Here \"var1\", \"var2\" etc are symbolic names for each variable, these can be any alphanumeric strings, the first character should not be a number. The special variable names \"t\", \"mag\", \"err\" and \"id\" are reserved for light curves themselves, and cannot be used here.\n\nFollowing the variable name, \"col1\", \"col2\", etc are the column numbers in the list file to read into the associated variables. If the column number is zero, then the variable will be created, but it will not be read-in from the list.\n\nIf using the \"combinelcs\" option with the \"-l\" input method for vartools, you may optionally give the \"combinelc\" keyword following the column number to provide a different set of values for points in a light curve that come from different combined light curve files. In this case the value of the variable on each line in the list should be a comma-delimited list of terms, with the number of terms matching the number of input light curve files that are being combined for that line in the input list file. If the delimiter option was specified to the \"combinelcs\" option of \"-l\", then the same delimiter should be used here as well.\n\nTwo additional optional control parameters are allowed after the column number (and optional \"combinelc\" keyword). This includes the variable type (options are \"double\", \"float\", \"int\", \"long\", \"short\", \"string\", \"char\", or \"utc\"), and a scanf-type format string. The default type is \"double\". If the column number is set to 0, then one must specify the type, while the format will be used to indicate how to initialize the variable. In this case fmt should be an analytic expression which can include any previously defined variables as well as the special variable \"NF\" which is the integer record number of the line in the list file (0 for the first light curve, 1 for the second, etc.). See \"vartools -functionlist\" for a list of supported functions, constants and operators.\n\n");
      commandfound=1;
    }
  if(all == 1 || (!strncmp(c,"-readall",8) && strlen(c) == 8))
    {
      printtostring(&s,"-readall\n\n");
      printtostring(&s,"Use this option to force the program to read in all the light curves at once. If not specified, this mode will only be used if a command that requires storing all the light curves in memory is issued.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-ascii",6) && strlen(c) == 6))
    {
      printtostring(&s,"-ascii\n\n");
      printtostring(&s,"Deprecated. By default all periodograms are now output in ascii format. This option does nothing, and is only included so to prevent scripts made with older versions of vartools from failing. Use the \"-binaryperiodogram\" option to output periodograms in binary.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-binaryperiodogram")))
    {
      printtostring(&s,"-binaryperiodogram\n\n");
      printtostring(&s,"This option causes periodograms to be output in binary format rather than the default ascii format. The format will be an integer giving the size of the periodogram, followed by double arrays of this size, one for each column included in the ascii version of the periodogram.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-bufferlines")))
    {
      printtostring(&s,"-bufferlines Nlines\n\n");
      printtostring(&s,"If this is specified then Nlines will be buffered within VARTOOLS before being written to standard out. This buffering is separate from the system buffering done on stdout itself, which may be turned off with the -nobuffer option. The -bufferlines option only has an effect if the -parallel option is used, and will help speed up the processing by preventing threads from waiting on each other to output results. The tradeoff with using a larger buffer is that more memory is used, and results will be output less frequently. When -bufferlines is not given, the buffer size defaults to max(32, 2*Nproc) where Nproc is the value passed to -parallel — this guarantees that effective parallelism is not capped by the buffer size for thread counts up to ~16, and scales appropriately for higher Nproc.  Setting Nlines below the value of Nproc will cap effective parallelism at Nlines (any thread that finishes a light curve will spin waiting for a free buffer until another thread's row has been flushed).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-jdtol",6) && strlen(c) == 6))
    {
      printtostring(&s,"-jdtol jdtol\n\n");
      sprintf(s2,"Time measurements within jdtol of each other are considered equal. The default value is %f days.\n\n", DEFAULT_JDTOL);
      printtostring(&s,s2);
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-matchstringid",14) && strlen(c) == 14))
    {
      printtostring(&s,"-matchstringid\n\n");
      printtostring(&s,"If this option is specified then commands that require image-point matching will use a string-id for each image rather than by comparing the jd values. If this option is set then the \"stringid\" column for each light curve must be specified with the -readformat option.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-nobuffer",9) && strlen(c) == 9))
    {
      printtostring(&s,"-nobuffer\n\n");
      printtostring(&s,"If this is specified then stdout will not be buffered, by default it is buffered.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-setlcname")))
    {
      printtostring(&s,"-setlcname name\n\n");
      printtostring(&s,"Override the light-curve name VARTOOLS uses internally when reading the LC from standard input (i.e. when '-i -' was given).  By default such an LC is named 'stdin', which appears in the output statistics 'Name' column and in any '%s' substitutions performed by 'nameformat' (and similar) options on commands that write per-LC output files.  Use this option to give the LC a meaningful name (e.g. the original on-disk filename) so the output table and per-LC filenames carry that name instead.\n\nHas no effect when '-i' was used to read an actual file path or when '-l' (list mode) was given; in those cases the name is taken from the file or list as usual.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-quiet",6) && strlen(c) == 6))
    {
      printtostring(&s,"-quiet\n\n");
      printtostring(&s,"If this is specified the output table will not be generated, however any calls to output light curves, periodograms etc. will still be executed.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-randseed",9) && strlen(c) == 9))
    {
      printtostring(&s,"-randseed seed\n\n");
      printtostring(&s,"Use this to set the seed for the random number generator. The seed should be an integer, or you may use the word \"time\" to seed the generator with the system clock. If this is not specified the seed value will be 1.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-numbercolumns",14) && strlen(c) == 14))
    {
      printtostring(&s,"-numbercolumns\n\n");
      printtostring(&s,"Prefix each column name in the header with its column number.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-redirectstats",14) && strlen(c) == 14))
    {
      printtostring(&s,"-redirectstats statsfile [\"append\"]\n\n");
      printtostring(&s,"Output the statistics to the file statsfile rather than to stdout. If the \"append\" keyword is given, then the statistics will be appended to that file. This is useful if you wish to output processed light curves to stdout as part of a pipeline.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-oneline",8) && strlen(c) == 8))
    {
      printtostring(&s,"-oneline\n\n");
      printtostring(&s,"Output each statistic on a separate line rather than using the default of outputing a table. This option can provide more readable output when processing a single light curve. It is not suggested when processing a list of light curves.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-startcommandnumber",19) && strlen(c) == 19))
    {
      printtostring(&s,"-startcommandnumber N\n\n");
      printtostring(&s,"Offset the auto-generated suffix on every command's output column names by the non-negative integer N. For example, without this option the first command's output columns end in \"_0\", the second in \"_1\", and so on; with \"-startcommandnumber 5\" they instead end in \"_5\", \"_6\", etc. Commands that have an explicit \"-columnsuffix\" preceding them are unaffected. This option is primarily intended for use by pyvartools when continuing a chained sequence of commands across multiple vartools invocations: it lets the second invocation's output column names pick up where the first left off, so that prior output values (which pyvartools injects as scalar variables) do not collide with new output columns of the same command. Direct CLI users will rarely need this flag.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-printallscalars",16) && strlen(c) == 16))
    {
      printtostring(&s,"-printallscalars\n\n");
      printtostring(&s,"In addition to the usual -oneline output, append one line per per-star variable (vectortype SCALAR, PERSTARDATA, or INLIST) in the format:\n\n\tVARTOOLS_SCALAR:varname = value\n\nThese lines are emitted for every user-defined scalar, per-star listvar, and input-list variable currently registered in the pipeline, immediately after the OUTCOLUMN lines for each light curve. Requires -oneline (using -printallscalars without -oneline is an error). This option is primarily intended for use by pyvartools to round-trip scalar state across chained command invocations. Direct CLI users can use it to dump the values of all user-defined scalar variables from an -expr command, but it is not needed for normal output.\n\n");
      commandfound = 1;
    }
#ifdef PARALLEL
  if(all == 1 || (!strncmp(c,"-parallel",9) && strlen(c) == 9))
    {
      printtostring(&s,"-parallel Nproc\n\n");
      printtostring(&s,"Process up to Nproc light curves in parallel. Note that if this option is used light curve results will be output in the order that they are finished processing, which is not necessarily the order of the input list.\n\n");
      commandfound = 1;
    }
#endif
#ifdef DYNAMICLIB
  if(all == 1 || (!strcmp(c,"-L")))
    {
      printtostring(&s,"-L libraryfile\n\n");
      printtostring(&s,"Dynamically load a user compiled library defining a new light curve processing command. Here libraryfile is the name of the library. This option allows users to develop their own commands to be incorporated into vartools. See the ReadME file in the USERLIBS directory included with this distribution for examples of how to write, compile, and use your own vartools command libraries. Explicitly loading the library with the \"-L\" option is needed only if the library is not installed in the userlibs install. See also the \"-F\" option which can be used to load libraries defining new functions for use with the analytic expression evaluator.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-F")))
    {
      printtostring(&s,"-F libraryfile\n\n");
      printtostring(&s,"Dynamically load a user compiled library defining new functions which may be used in the evaluation of analytic expressions. Here libraryfile is the name of the library. This option allows users to define their own functions that may be used with the \"-expr\", \"-linfit\", \"-if\", and other commands that handle analytic expressions. See the ReadME file in the USERFUNCS directory included with this distribution for examples of how to write, compile, and use your own analytic function libraries. See also the \"-L\" option which can be used to load libraries defining new vartools processing commands.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-f")))
    {
      printtostring(&s,"-f functodefine\n\n");
      printtostring(&s,"Define an analytic function. Here functodefine should have the format \"funcname(arg1,arg2,....,argN)=function_expression\". Once defined, the function may then be used in subsequent analytic expressions given on the command line.\n\n");
      commandfound = 1;
    }
#endif
  if(all == 1 || !strcmp(c,"-log-command-line"))
    {
      printtostring(&s,"-log-command-line\n\n");
      printtostring(&s,"Print the command-line syntax given to vartools as a comment to the output ascii table, before giving the header.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-skipmissing"))
    {
      printtostring(&s,"-skipmissing\n\n");
      printtostring(&s,"Do not abort if a missing or unreadable light curve file is encountered. Instead skip the light curve and proceed with others in the list.\n\n");
      commandfound=1;
    }
  if(all == 1 || !strcmp(c,"-fitsdropnan"))
    {
      printtostring(&s,"-fitsdropnan\n\n");
      printtostring(&s,"By default, when reading a binary FITS table light curve, any row that is NULL (or NaN) in one or more of the columns being read is kept, with the NULL/NaN entries read in as NaN (for floating-point columns). This makes FITS input behave like ASCII input, where NaN values are read in and left for individual commands to handle. Give this option to instead drop any such row from the light curve. Note that NULL entries in integer or string columns cannot be represented as NaN; when the rows are kept, the raw value returned by cfitsio is used for those columns. This option has no effect on ASCII light curve input.\n\n");
      commandfound=1;
    }
  if(all == 1 || !strcmp(c,"-noskipempty"))
    {
      printtostring(&s,"-noskipempty\n\n");
      printtostring(&s,"By default empty light curves are skipped and not included in the output table. To not skip these, and include them in the output, give this option. Note that this option does not have an effect if the -readall option is used.\n\n");
      commandfound=1;
    }
#ifdef VARTOOLS_VERSION
  if(all == 1 || !strcmp(c,"-version"))
    {
      printtostring(&s,"-version\n\n");
      printtostring(&s,"Output the VARTOOLS version number at the start of the output ascii table.\n\n");
      commandfound = 1;
    }
#endif
  if(all == 1)
    {
      printtostring(&s," Commands:\n\n");
      commandfound = 1;
    }
#ifdef USECFITSIO
  if(all == 1 || (!strcmp(c,"-addfitskeyword")))
    {
      listcommands_noexit("-addfitskeyword",p,&s);
      printtostring(&s,"Add a keyword to the header of any subsequently output fits-format light curves. Parameters are as follows:\n\n");
      printtostring(&s,"keyword - The header keyword to add.\n\n");
      printtostring(&s,"\"combinelc\" lcnumvar - optionally add multiple keywords, one per value of the lcnumvar variable. In this case 'keyword' should be a format rule with instances of \"%d\" replaced with the unique values of lcnumvar. If using the \"var\" option below, the value of that variable will be evaluated at the first instance in the light curve where lcnumvar takes on a new unique value. Use this option for example, to log the values of a combinelc variable specified with -inlistvars into a light curve header.\n\n");
      printtostring(&s,"\"TDOUBLE\" | \"TINT\" | \"TLONG\" | \"TSTRING\" - The datatype to use for the keyword.\n\n");
      printtostring(&s,"\"fix\" val - set the value to a fixed value set on the command-line for all light curves.\n\n");
      printtostring(&s,"\"var\" variable - set the value to the contents of a variable.\n\n");
      printtostring(&s,"\"comment\" commentstring - optionally include a comment string for this header keyword.\n\n");
      printtostring(&s,"\"primary\" | \"extension\" - by default the keyword will be appended to the end of the primary header. Optionally put it at the end of the header for the table extension by using the \"extension\" option, or explicitly set it to the primary header by using the \"primary\" option.\n\n");
      printtostring(&s,"\"append\" | \"update\" - by default, if the keyword already exists in the header, it will be updated. Optionally append the same keyword again if it already exists by using the \"append\" option, or set the \"update\" option to explicitly indicate this behavior.\n\n");
      commandfound = 1;
    }
#endif
  if(all == 1 || (!strncmp(c,"-addnoise",9) && strlen(c) == 9))
    {
      listcommands_noexit("-addnoise",p,&s);
      printtostring(&s,"Add time-correlated noise to the light-curve. The noise is assumed to be Gaussian. The user must specify the model to be assumed for time correlations. Options include:\n\n");
      printtostring(&s,"\"white\" - pure white noise without a time-correlated component. This noise is parameterized by the standard deviation, sig_white.\n\n");
      printtostring(&s,"\"squareexp\" - a Gaussian-process with a squared-exponential covariance matrix. The covariance between times t_i and t_j is given by sig_white*sig_white*delta_ij + sig_red*sig_red*exp(-(t_i-t_j)^2/2/rho^2) where delta_ij is the Kronecker delta function, and sig_white, sig_red and rho are parameters of the model. Note that rho and sig_red must both be greater than zero. The sig_white term allows for an additional noise component that is uncorrelated in time. The optional \"bintime\" keyword can be used to chunk the light curve into timebins of a specified duration and independently simulate the correlated noise over each bin. This can speed up the simulation substantially in cases where the full light curve duration is much longer than the correlation timescale.\n\n");
      printtostring(&s,"\"exp\" - a Gaussian-process with an exponentially decaying covariance matrix. The covariance between times t_i and t_j is given by sig_white*sig_white*delta_ij + sig_red*sig_red*exp(-(t_i-t_j)/rho) where delta_ij is the Kronecker delta function, and sig_white, sig_red and rho are parameters of the model. Note that rho and sig_red must both be greater than zero. The sig_white term allows for an additional noise component that is uncorrelated in time. The optional \"bintime\" keyword can be used to chunk the light curve into timebins of a specified duration and independently simulate the correlated noise over each bin. This can speed up the simulation substantially in cases where the full light curve duration is much longer than the correlation timescale.\n\n");
      printtostring(&s,"\"matern\" - a Gaussian-process with a Matern covariance matrix. The covariance between times t_i and t_j is given by sig_white*sig_white*delta_ij + sig_red*sig_red*C(nu,x)*K_nu(x) with x=sqrt(2*nu)*(|t_i-t_j|)/rho and C(x,y)=(2^(1-x)/Gamma(x))*(y)^x with K_nu being the modified Bessel function of the second kind, and Gamma the usual gamma function. In this case the parameters are nu, rho, sig_white, and sig_red.  All but sig_white must be greater than zero. The sig_white term allows for an additional noise component that is uncorrelated in time. The optional \"bintime\" keyword can be used to chunk the light curve into timebins of a specified duration and independently simulate the correlated noise over each bin. This can speed up the simulation substantially in cases where the full light curve duration is much longer than the correlation timescale.\n\n");
#ifdef _HAVE_GSL
      printtostring(&s,"\"wavelet\" - the sum of a red-noise component with a power-spectral-density proportional to 1/f^gamma (gamma must satisfy -1~<~gamma~<~1) with standard deviation sig_red, and a white noise component with standard deviation sig_white. The red-noise is generated using the method of \"McCoy and Walden, 1996, Journal of Computational and Graphical Statistics, Vol 5, No. 1, pp. 26-56 (section 4.2).\"\n\n");
#endif
      printtostring(&s,"For each of the parameters nu, rho,");
#ifdef _HAVE_GSL
      printtostring(&s," gamma,");
#endif
      printtostring(&s," sig_red, and sig_white, one may either use the \"fix\" keyword and specify the value on the command-line, or use the \"list\" keyword in which case the value is read-in from the input list (optionally give the column in the list with the \"column\" keyword, if not specified the next free column is assumed).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-alarm",6) && strlen(c) == 6))
    {
      listcommands_noexit("-alarm",p,&s);
      printtostring(&s,"Calculate the alarm variability statistic for each light curve. Optionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded. Cite Tamuz, Mazeh, and North 2006, MNRAS, 367, 1521 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-vonNeumann",11) && strlen(c) == 11))
    {
      listcommands_noexit("-vonNeumann",p,&s);
      printtostring(&s,"Calculate the von Neumann (1941) ratio eta = delta^2 / s^2, where delta^2 = sum_i (y[i+1] - y[i])^2 / (N-1) is the mean-square successive difference and s^2 = sum_i (y[i] - <y>)^2 / N is the variance of the light curve. The statistic is order-dependent: the light curve will be time-sorted automatically before the calculation. For uncorrelated Gaussian noise the expected value is 2 with variance ~4/N; smoothly varying (positively correlated) signals drive eta well below 2, while anti-correlated signals push eta above 2. Widely used as a variability indicator for sparse and unevenly sampled photometric time series.\n\nUse the \"weighted\" keyword to switch to an inverse-variance-weighted form: per-point weights w_i = 1/sigma_i^2 enter the variance and pairwise weights w_pair_i = 1/(sigma_i^2 + sigma_{i+1}^2) enter the mean-square successive difference. The weighted ratio is computed as eta_w = (2N/(N-1)) * sum w_pair_i (y[i+1] - y[i])^2 / sum w_i (y_i - <y>_w)^2; the (2N/(N-1)) prefactor restores E[eta_w] = 2 for white noise regardless of the sigma distribution (a raw ratio-of-weighted-averages instead converges to <w>/<w_pair>, which equals 2 only for homoscedastic errors). For homoscedastic sigma the weighted form reduces exactly to the unweighted form. Points with NaN magnitude (or NaN / non-positive uncertainty when weighted) are dropped.\n\nUse \"maskpoints\" maskvar to exclude points where maskvar <= 0 from the calculation.\n\nOutput column VonNeumann_Ratio_N contains the eta value for command N.\n\nCite von Neumann, J. 1941, Annals of Mathematical Statistics, 12, 367; for astronomical applications see Sokolovsky, K. V., et al. 2017, MNRAS, 464, 274.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-aov",4) && strlen(c) == 4))
    {
      listcommands_noexit("-aov",p,&s);
      printtostring(&s,"Perform an AoV period search on the light curves using phase binning. Specify \"Nbin\" and a number to change the number of bins used from the default value of 8. minp and maxp are the minimum and maximum periods to search. The intial search will use a frequency resolution of subsample/T where T is the baseline of the light cruve. The peak periods will be refined using a resolution of finetune/T. For Nbin, minp, maxp, subsample and finetune, optionally use the \"var\" or \"expr\" keyword to set the parameter to the value of a variable or an analytic expression, otherwise just give the value on the command-line to fix it for all light curves. The program will output the Npeaks highest peaks in the periodogram of the light curve. By default the program will output, for each peak, the period, the theta_aov statistic, the signal to noise ratio (theta_aov~-~<theta_aov>)/RMS(theta_aov), and the negative natural logarithm of the formal false alarm probability (this is calculated from the value of theta_aov using the Horne and Baliunas, 1986, ApJ, 302, 757 estimate for the bandwidth penality). operiodogram should be either 0 or 1. If it is set to 1 then the periodogram for each light curve will also be output to the directory outdir, with the suffix \".aov\". The first column in the output is the period, the second column is theta_aov. If the \"whiten\" keyword is given, then the light curve will be whitened at each peak period and the periodogram will be recomputed before searching for the next peak period. The average and RMS theta_aov used for each peak are computed on the whitened periodogram. The output spectrum will contain the Npeaks computed periodograms. Use the \"clip\" keyword to change the clipping parameters for calculating the average and RMS of the power spectrum when computing the SNR value of a peak. clip is the sigma-clipping factor, and clipiter is a flag that is 1 or 0 to toggle iterative clipping. By default iterative 5-sigma clipping is used. Use the keyword \"uselog\" to output the log(theta_aov) SNR instead of the standard statistics (this is the original behavior for this command), i.e. the statistic is (<-ln(theta_aov)>~-~ln(theta_aov))/RMS(-ln(theta_aov)) where the average and RMS are taken over the entire periodogram for a light curve, in this case the output will also include the average and RMS of -ln(theta_aov). Use the \"fixperiodSNR\" option to output the AoV statistic, SNR etc at a specified period. See the help for the \"-LS\" command for an explanation of the syntax.\n\nBy default any reported peak at a frequency that is a lower-order rational multiple of a stronger peak's frequency (a harmonic) is not reported; its slot is instead back-filled with the next distinct peak. Use the \"reportharmonics\" keyword to report these harmonically related peaks.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the periodogram. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nCite Schwarzenberg-Czerny, A., 1989, MNRAS, 241, 153 and Devor, J., 2005, ApJ, 628, 411 if you use this tool. (The Devor citation is needed because this code is based on his implementation of AoV).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-PDM",4) && strlen(c) == 4))
    {
      listcommands_noexit("-PDM",p,&s);
      printtostring(&s,"Perform a Phase Dispersion Minimization (PDM) period search on the light curves (Stellingwerf 1978, ApJ, 224, 953). The first argument selects the variant: \"step\" computes the classic Stellingwerf 1978 statistic from fixed phase bins; \"linterp\" uses linear interpolation between bin means at the bin centres (cuvarbase default); \"multicover\" averages theta over Nc phase-shifted bin sets, each with Nb=Nbin bins per cover, shifted by 1/(Nbin*Nc) between covers. Multicover reduces the bin-edge sensitivity of step PDM; Nc defaults to 2 when the multicover variant is selected. Schwarzenberg-Czerny (1997) explicitly notes that the analytic FAP distribution is unknown for Nc > 1 (the per-cover theta values are correlated and the chi-square decomposition no longer holds); for multicover we report the same analytic FAP as the step variant with Nb bins, which is approximate. For a calibrated multicover FAP, use the bootstrap option.\n\nThe \"tophat\" and \"gauss\" variants are binless: there is no fixed phase grid. For each point j the model mu_j is a local weighted mean of phase-neighbours. With \"tophat\", mu_j averages all points k with phase distance |dphi_jk| <= dphi (a hard window of half-width dphi). With \"gauss\", points are weighted by a Gaussian kernel of sigma dphi: weight_k = w_k * exp(-0.5 * (dphi_jk/dphi)^2). Binless variants cost O(N^2) per trial period (no fine-binning shortcut), so these are much slower than the binned variants. The analytic FAP is computed with the same single-cover Beta formula and should be treated as approximate for binless variants -- the binless residuals are not a within-bin pooled sum of squares, so the SCz 1997 ANOVA derivation does not strictly apply.\n\nSpecify \"Nbin\" and a number to change the number of phase bins used from the default value of 8. If using the \"multicover\" method, the number of coverages can be controlled with the \"Nc\" keyword (default is 2). The \"dphi\" keyword sets the window half-width (tophat method) or kernel sigma (gauss method); the default is 0.05 (cuvarbase convention).\n\nminp and maxp are the minimum and maximum periods to search. The initial search uses a frequency resolution of subsample/T where T is the baseline of the light curve; peak periods are refined using a resolution of finetune/T.\n\nFor Nbin, Nc, dphi, minp, maxp, subsample and finetune, optionally use the \"var\" or \"expr\" keyword to set the parameter to the value of a variable or an analytic expression evaluated per light curve; otherwise just give the value on the command line to fix it for all light curves.\n\nNpeaks is the number of peaks to report; operiodogram is 0 or 1, set to 1 to dump the periodogram to outdir with suffix \".pdm\". The output for each peak includes the period (PDM_Period_N_M), the theta statistic (PDM_Theta_N_M, lower is better; 1 = random, 0 = perfectly coherent), the signal-to-noise ratio (PDM_SNR_N_M), and the negative natural logarithm of the formal false-alarm probability (PDM_NEG_LN_FAP_N_M). The theta statistic is the unscaled ratio SS_within / SS_total (matching cuvarbase), not Stellingwerf's original (N-1)/(N-M)-scaled form; the two differ by at most one part in N for typical light-curve sizes.\n\nPDM_SNR_N_M is reported as (theta_mean - theta_peak)/theta_rms, where theta_mean and theta_rms are computed over the periodogram after iterative sigma-clipping that excludes values below theta_mean - clip*theta_rms (so the signal peaks do not contaminate the noise estimate). Use the \"clip\" keyword to override the defaults; clip is the sigma-clipping factor and clipiter is 0 or 1 to disable or enable iterative clipping. The default is 5-sigma iterative clipping (clip 5 1), matching -aov. Note that the periodogram-mean-and-rms SNR is a poor significance statistic for PDM (the empirical periodogram distribution is highly non-Gaussian and the signal peaks themselves perturb the estimate even after clipping); it is reported for parity with -aov and for users who find it useful for quick ranking. Prefer PDM_NEG_LN_FAP_N_M when comparing across light curves or thresholding for detections.\n\nBy default points are weighted by 1/sigma^2 if the input light curve has meaningful errors. Use the keyword \"noerr\" to force uniform weighting.\n\nPDM_NEG_LN_FAP_N_M is the negative natural logarithm of the formal false-alarm probability, computed from the incomplete-beta distribution derived in Schwarzenberg-Czerny (1997, ApJ, 489, 941): under H_0, theta is distributed as Beta((N-M)/2, (M-1)/2) by Cochran's theorem applied to the ANOVA decomposition SS_total = SS_within + SS_between. The reported value includes an effective-trials-factor correction based on the number of independent frequencies in the search. This analytic FAP is rigorous for the \"step\" variant under standard ANOVA assumptions (Gaussian residuals, independent observations, bins populated enough for the chi-square decomposition); for the \"linterp\" variant the same formula is applied as an approximation, because the linearly-interpolated per-point model breaks the orthogonal SS decomposition the Beta result rests on.\n\nUse the \"fixperiodSNR\" keyword to additionally report the PDM statistic at a specified period (PDM_PeriodFix_M, PDM_Theta_PeriodFix_M, PDM_SNR_PeriodFix_M, PDM_NEG_LN_FAP_PeriodFix_M). The period can be taken from the most recent -aov / -aov_harm command (\"aov\"), the most recent -LS (\"ls\"), the most recent -PDM (\"pdm\"), the most recent -Injectharm (\"injectharm\"), a fixed value (\"fix\" P), the input list (\"list\" with an optional column number via \"column\"), or any previously computed statistic by name or column number (\"fixcolumn\").\n\nUse the \"whiten\" keyword to enable iterative pre-whitening between peaks: after the top peak is found, a step-bin phase model at that period is subtracted from the light curve and the periodogram is recomputed for the next peak.  Each cycle gets its own clipped mean/RMS for SNR (output columns Mean_PDM_Theta_N_M and RMS_PDM_Theta_N_M, one pair per peak).  When operiodogram is set, the dump file gains one column per whitening cycle (PDM_WhitenCycle_0, PDM_WhitenCycle_1, ...).  The whitening model is the step bin mean for every variant; this matches -aov_harm's convention.\n\nUse \"bootstrap\" Nboot to switch the FAP from the analytic SCz Beta to an empirical estimate calibrated from Nboot shuffled-LC trials.  Each trial samples the magnitudes with replacement, recomputes the periodogram, and records the minimum theta.  Peak FAP is read from the empirical CDF for peaks within the bootstrap range; for peaks more extreme than any trial, a linear relation between log10(theta) and log10(FAP) fit to the most-extreme 10% of the bootstrap distribution is used to extrapolate (the log-log form matches the small-theta asymptotic I(theta; b, a) ~ theta^b).  Bootstrap mirrors -LS's bounded-statistic branch.  When bootstrap is used with whiten, the bootstrap distribution is calibrated once from the original light curve.  Bootstrap is allowed with the binless tophat/gauss variants but the process can be very slow on long light curves.\n\nBy default any reported peak at a frequency that is a lower-order rational multiple of a stronger peak's frequency (a harmonic) is not reported; its slot is instead back-filled with the next distinct peak. Use the \"reportharmonics\" keyword to report these harmonically related peaks.\n\nUse the \"maskpoints\" keyword followed by the name of a vector to exclude points from the periodogram calculation: points with maskvar > VARTOOLS_MASK_TINY are included, others are excluded.\n\nCite Stellingwerf, R. F., 1978, ApJ, 224, 953 and Schwarzenberg-Czerny, A., 1997, ApJ, 489, 941 if you use this tool. See also Zalian, C., Chadid, M., & Stellingwerf, R. F., 2014, MNRAS, 440, 68 for a modern restatement. The \"linterp\" variant follows the implementation in cuvarbase (https://github.com/johnh2o2/cuvarbase).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-FTP",4) && strlen(c) == 4))
    {
      listcommands_noexit("-FTP",p,&s);
      printtostring(&s,"Perform a Fast Template Periodogram (FTP) search on the light curves (Hoffman et al. 2021, arXiv:2101.12348). FTP is a non-linear extension of the Generalized Lomb-Scargle periodogram that fits a known periodic template shape M(phi) at each trial period instead of a single sinusoid; it can be used when the signal shape is known a priori (RR Lyrae, Cepheids, delta Scutis with a calibrated template).\n\nThe template is a truncated Fourier series of length H,\n   M(phi) = sum_{n=1..H} [c_n cos(n phi) + s_n sin(n phi)],\nspecified by one of the following template-source modes:\n\n   'file' template_file -- read c_n, s_n directly from a two-column whitespace-separated ASCII file. The file has H rows; column 1 is c_n, column 2 is s_n; H is inferred from the file's row count. Lines starting with '#' and blank lines are ignored.\n\n   'fitlc' lc_path <'ascii' t_col mag_col err_col | 'fits' t_colname mag_colname err_colname> Nharm period -- build the template by fitting a Fourier series to the light curve at lc_path. Format token 'ascii' takes 1-indexed integer column numbers (use err_col=0 for an unweighted fit); 'fits' takes string column names from the first table HDU (use err_colname='none' or '' for an unweighted fit). Following the -harmonicfilter / -Injectharm convention, Nharm counts the harmonics ABOVE the fundamental, so Nharm=0 fits only the fundamental, Nharm=1 fits the fundamental plus its first harmonic, and so on. The total number of c_n, s_n pairs in the resulting template is Nharm+1. The fit minimises the weighted chi-square of  c_0 + sum_{n=1..Nharm+1} [c_n cos(n omega t) + s_n sin(n omega t)]  with omega = 2*pi/period; the constant c_0 is dropped (the FTP template is zero-mean by construction) and c_n / s_n are scaled so that the half peak-to-peak amplitude of the resulting model is 1. The number of harmonics needed depends on how non-sinusoidal the template is.\n\n   'inline' Nharm <c1 spec> <s1 spec> <c2 spec> <s2 spec> ... -- specify the 2*(Nharm+1) coefficients c_1, s_1, c_2, s_2, ..., c_{Nharm+1}, s_{Nharm+1} directly on the command line.  Each <spec> is either a literal floating-point value, or 'var' followed by a variable name, or 'expr' followed by an expression in quotes -- the var/expr forms are evaluated per light curve, so the template can vary across LCs when driven from per-LC variables or expressions.  Nharm follows the same convention as the fitlc mode (counts harmonics above the fundamental).  No mean-subtraction or amplitude normalisation is applied -- the user is responsible for supplying c_n, s_n with the desired scale.\n\n   'filelist' ['column' colnum] -- read each light curve's template file path from a column of the input list (the LC list passed via -l).  The optional 'column' keyword followed by a 1-indexed integer selects which column holds the template path; if omitted, the next available column is used (consistent with -fixperiodSNR 'list' in -aov / -PDM).  Each LC's template is loaded lazily just before its periodogram runs, so the number of harmonics H is per-LC and can differ across the list.  Format of each template file matches 'file' mode (two whitespace-separated columns c_n, s_n; H inferred from row count).  If a particular LC's template fails to load (missing file, malformed contents), that LC is skipped with a stderr warning and its output columns are filled with sentinel values; the rest of the list continues.\n\nminp and maxp are the minimum and maximum periods to search. The initial search uses a frequency resolution of subsample/T where T is the baseline of the light curve; peak periods are refined using a resolution of finetune/T. For minp, maxp, subsample and finetune, optionally use the 'var' or 'expr' keyword to set the parameter to the value of a variable or an analytic expression evaluated per light curve; otherwise give the value on the command line to fix it for all light curves.\n\nNpeaks is the number of peaks to report; operiodogram is 0 or 1, set to 1 to dump the periodogram to outdir with suffix '.ftp'. The output for each peak includes the period (FTP_Period_N_M), the FTP power statistic (FTP_Power_N_M, in [0,1]; higher is better, 1 = template fits the data exactly), the signal-to-noise ratio (FTP_SNR_N_M = (peak - clipped_mean)/clipped_rms over the periodogram), the negative-amplitude flag (FTP_NegAmp_N_M; see below), and the best-fit phase shift in radians (FTP_Theta_N_M). Per-LC clipped mean and RMS of the periodogram are also reported (Mean_FTP_Power_M, RMS_FTP_Power_M).\n\nFor non-sinusoidal templates, an amplitude theta_1 < 0 is NOT a phase shift -- it corresponds to a flipped template, which generally does not match the input signal. By default, the search reports the global maximum of the periodogram regardless of the sign of theta_1, with FTP_NegAmp_N_M = 1 when the best fit had theta_1 < 0; the user can filter on this column to reject suspect peaks. Use the 'posamponly' keyword to skip negative-amplitude solutions during the search; the periodogram value is then taken from the best positive-amplitude fit only.\n\nBy default points are weighted by 1/sigma^2 if the input light curve has meaningful errors. Use the keyword 'noerr' to force uniform weighting.\n\nUse the 'clip' keyword followed by clip and clipiter to override the SNR-noise-estimate clipping defaults; clip is the sigma-clipping factor and clipiter is 0 or 1 to disable or enable iterative clipping. The default is 5-sigma iterative clipping (clip 5 1), matching -aov and -PDM.\n\nFTP_NEG_LN_FAP_N_M (per peak) reports -log(FAP).  By default the analytic Generalized Lomb Scargle Beta formula is used: under the H0 of Gaussian white noise, the FTP power at fixed frequency follows Beta(1, (N-3)/2), giving FAP_single = (1 - P)^((N-3)/2); an effective-trials correction m_eff = (1/minp - 1/maxp)*T is applied so NEG_LN_FAP = -log(m_eff) - ((N-3)/2)*log(1-P).  This is exact at H=1 (where FTP reduces to -LS / GLS) and an asymptotic approximation at H>1 (the template fit has two free parameters: amplitude theta_1 and phase shift theta_2).  Real light curves rarely satisfy the Gaussian-white-noise idealisation so the absolute number should be treated as a metric that correlates with significance rather than a calibrated probability.  Use 'bootstrap' Nboot to override with an empirically-calibrated FAP: Nboot shuffled-LC trials sample the magnitudes with replacement, recompute the periodogram, and record the maximum FTP power; the FAP is then read from the empirical CDF (or extrapolated via a log-log polynomial fit to the most-extreme 10% of the bootstrap distribution for peaks beyond all trials, mirroring -LS / -PDM bootstrap).  Bootstrap is calibrated once from the original LC and shared across all whitening cycles.\n\nUse the 'fixperiodSNR' keyword to additionally report the FTP statistic at a specified period (FTP_PeriodFix_M, FTP_Power_PeriodFix_M, FTP_SNR_PeriodFix_M, FTP_NegAmp_PeriodFix_M, FTP_Theta_PeriodFix_M).  The period can be taken from the most recent -aov / -aov_harm command ('aov'), the most recent -LS ('ls'), the most recent -PDM ('pdm'), the most recent -FTP ('ftp'), the most recent -Injectharm ('injectharm'), a fixed value ('fix' P), the input list ('list' with an optional column number via 'column'), or any previously computed statistic by name or column number ('fixcolumn').  The SNR uses the main periodogram's clipped mean/RMS as the noise estimate; the evaluation is against the original light curve even when 'whiten' is set.\n\nUse the 'whiten' keyword to enable iterative pre-whitening between peaks: after each peak (P, theta_2) is found, the best-fit FTP model  y_fit = theta_1 * M(omega t - theta_2) + theta_3  is subtracted from the LC and the periodogram is recomputed for the next peak.  Each cycle gets its own clipped mean/RMS for the SNR (output columns Mean_FTP_Power_N_M and RMS_FTP_Power_N_M, one pair per peak instead of the per-LC pair).  When operiodogram is set, the dump file includes one column per whitening cycle (FTP_WhitenCycle_0, FTP_WhitenCycle_1, ...).\n\nBy default any reported peak at a frequency that is a lower-order rational multiple of a stronger peak's frequency (a harmonic) is not reported; its slot is instead back-filled with the next distinct peak. Use the 'reportharmonics' keyword to report these harmonically related peaks.\n\nUse the 'maskpoints' keyword followed by the name of a vector to exclude points from the periodogram calculation: points with maskvar > 1.0e-7 are included, others are excluded.\n\nThe per-frequency optimisation is selectable via the 'method' keyword, which takes one of four values:\n\n   'auto' (default) -- pick polynomial when H (the total harmonic count, i.e. Nharm+1 for fitlc/inline modes) is at most 2, otherwise brute-force.\n\n   'brute' -- direct grid search over the phase shift theta_2 at 720-point resolution, followed by golden-section refinement.  Algorithmically correct to ~1e-12 by construction.\n\n   'poly' -- polynomial root-finding fast path, as described in the Hoffman et al. paper.\n\n   'verify' -- compute BOTH methods at every frequency, return the brute-force result, and emit a per-LC stderr summary of max|P_poly - P_brute| and the count of frequencies exceeding a 1e-3 tolerance.  Useful for confirming the polynomial path's accuracy on new templates.\n\nThe summations C_n, S_n etc. can be computed in two ways, selectable via the 'sums' keyword.  'direct' (the fallback) computes each frequency's sums via O(N*H) direct loops over the data points.  'nfft' batches the sums across all frequencies via the Non-equispaced FFT (libnfft3 + libfftw3), reducing the per-LC summation cost from O(N*H*Nf) to O(N*log(N*H) + Nf*H).  At N=10000 this is roughly a 4x speedup of the brute-force periodogram path.  The default ('auto') uses 'nfft' when vartools was built with --with-nfft (look for HAVE_NFFT3 in the configure log) and falls back to 'direct' otherwise.\n\nCite Hoffman, J., VanderPlas, J., Hartman, J. D., & Bakos, G. A. 2021, arXiv:2101.12348 if you use this tool. The reference Python implementation is at https://github.com/PrincetonUniversity/FastTemplatePeriodogram.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-aov_harm",9) && strlen(c) == 9))
    {
      listcommands_noexit("-aov_harm",p,&s);
      printtostring(&s,"Perform an AoV period search on the light curves using a multi-harmonic model. Nharm is the number of harmonics to use. minp and maxp are the minimum and maximum periods to search. The initial search will use a frequency resolution of subsample/T where T is the baseline of the light cruve. The peak periods will be refined using a resolution of finetune/T. For Nharm, minp, maxp, subsample and finetune, optionally use the \"var\" or \"expr\" keyword to set the parameter to the value of a variable or an analytic expression, otherwise just give the value on the command-line to fix it for all light curves. The program will output the Npeaks highest peaks in the periodogram of the light curve. The output for each peak includes the period, the theta_AoV statistic, the signal to noise ratio (theta_aov~-~<theta_aov>)/RMS(theta_aov), the false alarm probability (see the help for the \"-aov command\"), and the average and RMS of theta_aov. operiodogram should be either 0 or 1. If it is set to 1 then the periodogram for each light curve will also be output to the directory outdir, with the suffix \".aov_harm\". The first column in the output is the period, the second column is theta_aov. If the \"whiten\" keyword is given, then the light curve will be whitened at each peak period and the periodogram will be recomputed before searching for the next peak period. The average and RMS theta_aov output for each peak are computed on the whitened periodogram. The output spectrum will contain the Npeaks computed periodograms. Use the \"clip\" keyword to change the clipping parameters for calculating the average and RMS of the power spectrum when computing the SNR value of a peak. clip is the sigma-clipping factor, and clipiter is a flag that is 1 or 0 to toggle iterative clipping. By default iterative 5-sigma clipping is used. Use the \"fixperiodSNR\" option to output the AoV statistic, SNR etc at a specified period. See the help for the \"-LS\" command for an explanation of the syntax.\n\nBy default any reported peak at a frequency that is a lower-order rational multiple of a stronger peak's frequency (a harmonic) is not reported; its slot is instead back-filled with the next distinct peak. Use the \"reportharmonics\" keyword to report these harmonically related peaks.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the periodogram. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nCite Schwarzenberg-Czerny, A., 1996, ApJ, 460, L107 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-autocorrelation",16) && strlen(c) == 16))
    {
      listcommands_noexit("-autocorrelation",p,&s);
      printtostring(&s,"Calculate the discrete auto-correlation function (Edelson and Krolik 1988, ApJ, 333, 646), these are written out to outdir/basename.autocorr, start, stop and step are the times in days for sampling the auto-correlation. Note that rather than using the variance of the light curve in the denominator, we use the formal uncertainty (we do not subtract the \"measurement error\" from the variance as done in the Edelson and Krolik formula since this could lead to imaginary numbers in the case where \"measurement errors\" are overestimated). If you wish to use the variance in the denominator rather than the formal uncertainty you should issue the -changeerror command before calling this routine. Note that due to binning, when the variance is used in the denominator the autocorrelation function may be smaller than 1 unless the time step used is less than the time difference between any consecutive measurements in the light curve. Optionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-beyondNsigma",13) && strlen(c) == 13))
    {
      listcommands_noexit("-beyondNsigma",p,&s);
      printtostring(&s,"For each light curve, compute the fraction of magnitudes that lie more than N*sigma above the median and the fraction that lie more than N*sigma below the median, for a user-supplied list of N values:\n\n  frac_above_N = #{ x : x > median + N*sigma } / N_rej\n  frac_below_N = #{ x : x < median - N*sigma } / N_rej\n\nwhere N_rej is the number of finite magnitudes after NaN rejection.  Comparisons are strict (> and <).\n\nBy default sigma is the sample standard deviation.  If the optional \"useMAD\" keyword is given, sigma is taken to be 1.483 * median(|x - median(x)|) instead.  The factor 1.483 calibrates the MAD to the Gaussian standard deviation in the large-N limit, so \"3-sigma\" thresholds are roughly comparable across the two modes for clean Gaussian noise but the useMAD mode is more robust to heavy tails or outliers.\n\nThe default N values are 1, 3, and 5.  Use the optional \"Nvalues\" keyword followed by a comma-separated list to override the defaults; each value must be strictly positive, and duplicate values are rejected at parse time.  Floating-point values are accepted (e.g. Nvalues 1.5,2.5,4.0).\n\nNaN magnitudes are dropped before any statistic is computed; light curves with fewer than two finite magnitudes produce NaN output values.  When sigma is exactly zero (e.g. a degenerate distribution in which every magnitude equals the median) the fractions are reported as zero, since no point strictly exceeds a zero threshold.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 are included; points with maskvar <= 0 (or NaN) are excluded. This filter is applied alongside the NaN-rejection on the magnitudes.\n\nOutput column names are:\n\n  BEYONDNSIGMA_frac_above_NX.XX_M\n  BEYONDNSIGMA_frac_below_NX.XX_M\n\nwhere X.XX is the N value with two decimal places (e.g. N1.00, N2.50) and M is the 0-indexed command position in the pipeline.\n\nThe N=1 instance of this statistic corresponds to the Beyond1Std feature of Nun et al. 2015, \"FATS: Feature Analysis for Time Series\" (arXiv:1506.00010), generalized here to an arbitrary list of N values and to a choice of stddev or MAD scale.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-binlc",6) && strlen(c) == 6))
    {
      listcommands_noexit("-binlc",p,&s);
      printtostring(&s,"Bin the light curves in time (or phase if a -Phase command has already been issued). Use the \"average\" keyword to take the average of points in a bin, \"median\" to take the median of the points or \"weightedaverage\" to take the weighted average (for backward compatibility, you can also use the numbers 0, 1 or 2). One should specify either the binsize in units of the time coordinate (e.g. in phase if the light curves have been phased), or the number of bins to split the light curve time-span into. By default all other columns in the light curve will be binned in the same way, you can optionally change the binning type for some of the columns using the \"bincolumns\" keyword. If you do this, then the following string of the form var1[:stats][,var2[:stats2],...] is a comma separated list of variable names, with a statistics name appended to each variable following a \":\". The choices for statistics are the same as for the \"-stats\" command. By default the first bin begins at the initial time in the light curve (t0); if binshift is specified, the first bin start is shifted to t0 - binshift*binsize, where binshift is a dimensionless fraction of the binwidth (0 <= binshift < 1, e.g. binshift=0.5 produces a half-bin shift). Alternatively, if the \"T0\" keyword is used, then the user may specify the start of the first time bin for each light curve. The options here are \"fix\" to fix the parameter to a value given on the command-line, \"list\" to have the parameter read-in from the input light curve list (optionally giving the column number with the keyword \"column\", by default the next column in the list is used), \"fixcolumn\" to use a previously computed column from the output statistics file, or \"expr\" to set the value to an analytic expression which is evaluated for each light curve at the time this command is executed. Note that if the specified T0 is greater than the latest time in the light curve, the number of points in the resulting light curve is set to zero. If T0 is greater than the initial time in the light curve, but smaller than the final time in the light curve, than any observations with time less than T0 will be added to the first bin. If the \"tcenter\" keyword is given then the output time for each bin is the time at the center of the bin, if \"taverage\" is given then the time will be the average of the times of points that fall within the bin, if \"tmedian\" is given then the time will be the median of the times of points in the bin, and if \"tnoshrink\" is given then the size of the light curve will not be reduced by the binning, and instead all points in the light curve will be replaced by the binned value (for backward compatability, you can also use the numbers 0, 1, 2, or 3). If you only want to apply the binning to some of the columns in the light curve, but not all of them, you can give the \"tnoshrink\" keyword followed by \"bincolumnsonly\". In this case only the variables explicitely listed after \"bincolumns\" will be binned (this includes t, mag and err).\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to use in masking out points in the light curve from the calculation. Points with maskvar > 0 will be included in the binning, while others will be excluded. Note that if tnoshrink is given, then the binned values will still be calculated and reported at the masked-out times, but the masked points will not contribute themselves to the calculated binned values.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-BLS",4) && strlen(c) == 4))
    {
      listcommands_noexit("-BLS",p,&s);
      printtostring(&s,"This command runs BLS on the light curves.\n\nYou may set a fixed minimum and maximum q (fraction of orbit in transit) for the search, you can specify a minimum and maximum stellar radius to consider (in solar radii) in which case the qmin and qmax values are calculated for each trial period P as q~=~0.076~*~R**(2/3)~/~P**(2/3) (with P in days - this assumes R~=~M as an approximation for the lower main sequence), or you can specify a stellar density (in grams per cubic centimeter) and a minimum and maximum fraction of the expected transit duration (assuming a circular orbit) to consider. For all of these parameters either give the value on the command-line that will be used for processing all light curves, give the \"var\" keyword followed by the name of a previously created variable that will hold the value to use for each light curve, or give the \"expr\" keyword to evaluate an analytical expression to determine the value to use for each light curve.\n\nThe minimum and maximum periods to search are given in days (again either give the values on the command line, or use the \"var\" or \"expr\" keywords to give a variable or expression to evaluate to determine the values).\n\nGive either the \"nf\" keyword, the \"df\" keyword, or the \"optimal\" keyword to specify the number of trial frequencies, the frequency step-size, or to use Ofir's optimal frequency spacing. For the optimal method the density option must be used, and the subsampling factor should be specified. Use the \"var\" or \"expr\" keywords to provide a variable or analytic expression that returns the value to use, or just give the parameter value on the command-line if fixing it for all light curves.\n\nnbins is the number of phase bins to break the light curve into. Either give the value on the command-line, or use the \"var\" or \"expr\" keywords to provide a variable or expression.\n\ntimezone is the number to add to the julian date to get the local date (-7 for arizona), this is used to determine which nights different observations come from and thus to determine the fraction of delta-chi2 that comes from a single night.\n\nNpeak is the number of peaks in the BLS spectrum to find and report.\n\noutperiodogram is a flag that is set to 1 to output the BLS period vs. SN spectrum. outdir is the output directory for the BLS spectrum if outperiodogram is set to 1, \".bls\" will be appended to the filename.\n\nomodel is a flag set to 1 or zero that can be used to output the model for the light curve, the output directory is then given in modeloutdir, the suffix \".bls.model\" will be appended to the filename.\n\ncorrectlc is either 0 or 1, set to 1 it will subtract the transit model from the light curve before passing it to the next command.\n\nIf the optional \"extraparams\" keyword is specified, then a number of additional parameters are computed and output which may be useful for selecting transit candidates and excluding various false positives.\n\nIf the optional \"fittrap\" keyword is specified, the routine will fit a trapezoidal transit to each BLS peak. This allows a refined estimate of the transit time, duration and depth. In this case the output table will also include \"qingress\" which is the fraction of the transit duration covered by ingress, a value of 0 corresponds to a perfectly box-shaped transit, a value of 0.5 corresponds to a V-shaped transit.\n\nThe optional keyword \"nobinnedrms\" adjusts the way in which the BLS_SN statistic is calculated. When \"nobinnedrms\" is given the procedure runs faster, but the SN will tend to be suppressed for high significance detections. If this option is given use another parameter (delta chi2 or signal to pink noise) for selecting transits rather than BLS_SN. Note that in some cases the default behavior will suppress the signal at very high peaks (characterized by the periodogram going to zero in the center of a peak), to avoid this behavior use the \"nobinnedrms\" keyword.\n\nIf the optional keyword \"ophcurve\" is given then a model phase curve will be output to a file in the directory outdir with suffix \".bls.phcurve\" with phases between phmin and phmax and a uniform step size of phstep.\n\nIf the optional keyword \"ojdcurve\" is given then a model light curve will be output to a file in the directory outdir with suffix \".bls.jdcurve\" with times between the first and last times in the light curve with a uniform step size of jdstep.\n\nBy default the BLS spectrum is sampled at uniform frequency steps. To sample it at uniform steps in period or log(period) using the \"stepP\" or \"steplogP\" keywords.\n\nUse the optional \"adjust-qmin-by-mindt\" keyword to adaptively set the minimum q value to the maximum of qmin or mindt*frequency where mindt is the minimum time difference between consecutive points in the light curve. If this keyword is given you may also use the \"reduce-nbins\" keyword to adaptively reduce the number of phase bins at each frequency such that there are no more than 2 bins to sample a transit of duration qmin.\n\nBy default any peak in the spectrum at a frequency that is a lower order rational multiple of a frequency with a higher peak will not be reported. To report these harmonic frequencies use the \"reportharmonics\" keyword.\n\nWhen deciding whether two peaks are the same detection (either as exact duplicates or, by default, as rational-multiple harmonics), two periods are merged if their frequencies agree within Df. By default Df = 1/T, the Rayleigh frequency resolution appropriate for a sinusoidal signal, where T is the time baseline. Because a box-shaped transit of fractional width q is resolved on the finer scale q/T, the default 1/T tends to over-merge distinct transit peaks. Use the optional \"mergepeakdf\" keyword to control Df. Give \"mergepeakdf\" followed by \"transit\" and a multiplier mult to set Df = mult*q/T, where q is the fitted fractional transit duration at each candidate frequency (mult of order a few is recommended, since a single peak has a finite width of order q/T). Alternatively give \"mergepeakdf\" followed by a number factor to set Df = factor/T directly (\"mergepeakdf 1.0\" reproduces the default). The reported peaks are guaranteed to be separated from one another by at least Df: any lower-S/N peak left within Df of a stronger peak is dropped and its slot is back-filled with the next distinct peak (using the larger of the two peaks' q in transit mode). Note that in \"transit\" mode Df = mult*q/T uses the fitted box width q, which is typically well below 1, so whenever mult*q < 1 the merge resolution is finer than the default 1/T and this mode will report closely-spaced peaks that a 1/T merge would have combined into a single detection. Use the default, or \"mergepeakdf\" with a factor of at least 1, if you instead want peaks separated by at least the Rayleigh resolution 1/T.\n\nThe optional \"medsn\" keyword changes how the BLS_SN statistic is computed, replacing it for each peak with a median-filter-based signal-to-noise; the components of that S/N are additionally output as BLS_MedFiltPeakHeight, BLS_MedFiltLocalMean and BLS_MedFiltNoise. The SR spectrum is first detrended by subtracting a moving median computed over a frequency window of width medwindow cycles/day (given after the \"medwindow\" keyword; default 0.5). By default this window is a fixed frequency range, so it spans a varying number of spectrum bins when the frequency sampling is non-uniform (the \"optimal\", \"stepP\" or \"steplogP\" modes). Give the optional \"fixedsteps\" keyword (placed after the medwindow value when one is given, otherwise it applies to the default medwindow) to instead use a fixed number of frequency bins: the number is N~=~medwindow/df(1) rounded down and then reduced (if necessary) to the nearest odd value, where df(1) is the frequency-grid spacing at a reference frequency of 1~cycle/day, and that centred N-bin window is applied at every frequency (with the window shrinking symmetrically at the spectrum edges). This keeps the smoothing length a constant number of bins across the spectrum, which is useful for reproducibility across light curves under optimal sampling. For each reported peak the S/N is (peak_value - local_mean)/(1.4826*MAD), where peak_value is the detrended SR at the peak, local_mean is the mean of the detrended spectrum over the two side-bands innerN/T < |f-f_peak| < outerN/T (set with the \"innerN\" and \"outerN\" keywords; defaults 5 and 100, with T the light-curve time baseline), and MAD is the median absolute deviation of the whole detrended spectrum. This provides a robust signal-to-noise that is less sensitive to the shape of the periodogram baseline. By default the peaks are still selected and ordered by the standard BLS statistic; give the \"useforpeaks\" keyword to instead select and order the reported peaks by this median-filter S/N. When \"medsn\" is used, the S/N column of the output periodogram is also the median-filter S/N.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the BLS spectrum. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded. If correctlc=1, then the BLS model will be subtracted from all points in the light curve, including those with maskvar <= 0. If omodel=1, the output model file will only include the model evaluated at points with maskvar > 0.\n\nCite Kovacs, G., Zucker, S., Mazeh, T. 2002, A&A, 391, 369 if you use this tool. The reference for the optimal frequency sampling is Ofir, A. 2014, A&A, 561, A138.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-BLSFixPer",10) && strlen(c) == 10))
    {
      listcommands_noexit("-BLSFixPer",p,&s);
      printtostring(&s,"This command runs BLS at a fixed period on the light curves - it searches merely for the most transit-like signal at the specified period. The period comes either from the last aov command, from the last ls command, is specified in the input-list (by default it will be taken from the next available column, use the \"column\" keyword to specify the column), is fixed to the value given on the command-line for all light curves, it can be set to the value in an output column from a previously executed command, or it can be set to the value of an analytic expression. Like BLS you can either specify a minimum and maximum stellar radius to consider, or a minimum and maximum q to consider. Similarly you must specify the number of bins to use and the timezone.  omodel is 1 to output the model light curve to model_outdir (with \".blsfixper.model\" appended to the end of the file name. correctlc is 1 to subtract the transit model from the light curve before passing it to the next command. \"fittrap\" is an optional keyword, which if specified, fits a trapezoidal transit after running the BLS scan.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the fixed period BLS. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded. If correctlc=1, then the BLS model will be subtracted from all points in the light curve, including those with maskvar <= 0. If omodel=1, the output model file will only include the model evaluated at points with maskvar > 0.\n\nCite Kovacs, G., Zucker, S., Mazeh, T. 2002, A&A, 391, 369 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-BLSFixDurTc")))
    {
      listcommands_noexit("-BLSFixDurTc",p,&s);
      printtostring(&s,"This command runs BLS on the light curves with the transit duration and epoch (Tc) fixed, searching for the period that maximizes the BLS statistic. The transit duration is specified with the \"duration\" keyword, and the epoch of transit center is specified with the \"Tc\" keyword. Either give the values on the command-line (to use the same value for all light curves), set them to the value in an output column from a previously executed command, or set them to the value of an analytic expression. Like BLS you can either specify a minimum and maximum stellar radius to consider, or a minimum and maximum q to consider. You must also specify the minimum and maximum period to search, the number of bins to use, and the timezone. By default the transit depth will be optimized. To specify that depth as well, use the \"fixdepth\" keyword. omodel is 1 to output the model light curve to model_outdir (with \".blsfixdurtc.model\" appended to the end of the file name) or 0 not to. correctlc is 1 to subtract the transit model from the light curve before passing it to the next command. Use the \"fittrap\" keyword to fit a trapezoidal transit model after the period search.\n\nUse the optional \"mergepeakdf\" keyword to control the frequency resolution Df used to decide whether two spectrum peaks are the same detection, exactly as for the -BLS command: by default Df = 1/T (the Rayleigh resolution); \"mergepeakdf transit mult\" sets Df = mult*q/T using the fitted fractional transit width q at each candidate frequency; \"mergepeakdf factor\" sets Df = factor/T directly. The reported peaks are guaranteed to be separated by at least Df (duplicates are dropped and back-filled with the next distinct peak); note that in \"transit\" mode, whenever mult*q < 1, Df is finer than 1/T and closely-spaced peaks that a 1/T merge would combine will be reported separately.\n\nThe optional \"medsn\" keyword replaces the BLSFixDurTc_SN statistic with a median-filter-based signal-to-noise, exactly as for the -BLS command; BLSFixDurTc_MedFiltPeakHeight, BLSFixDurTc_MedFiltLocalMean and BLSFixDurTc_MedFiltNoise give its components, \"useforpeaks\" selects and orders the peaks by it, and the S/N column of the output periodogram is also the median-filter S/N.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the fixed duration-and-Tc BLS. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded. If correctlc=1, then the BLS model will be subtracted from all points in the light curve, including those with maskvar <= 0. If omodel=1, the output model file will only include the model evaluated at points with maskvar > 0.\n\nCite Kovacs, G., Zucker, S., Mazeh, T. 2002, A&A, 391, 369 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-BLSFixPerDurTc")))
    {
      listcommands_noexit("-BLSFixPerDurTc",p,&s);
      printtostring(&s,"This calculates some of the transit light curve statistics reported by BLS for a fixed period, transit duration and epoch. The period is either fixed to the value specified on the command line (using the \"period fix\" keywords), to the output of a previously executed command (using the \"period fixcolumn\" keywords), or it comes from the input list (using the \"list\" keyword; by default the next available column will be used, use the \"column\" keyword to instead specify the column). The transit duration, in the same units as the period, is similarly specified with the \"duration\" keyword, and an epoch of transit center is specified with the \"Tc\" keyword. By default the transit depth will be optimized. To specify that depth as well, use the \"fixdepth\" keyword. If the depth is specified, then the fractional ingress and egress duration (relative to half the total duration) can be specified with the \"qgress\" option. The timezone, used to determine the fraction of delta-chi2 that comes from a single night of observations, should then be specified. The parameter omodel is set to 1 to output a model light curve (give also the directory where the model should be output) or 0 not to. The parameter correctlc should be set to 1 to subtract the transit model from the light curve, or 0 to not. Use the \"fittrap\" keyword to fit a trapezoid transit model to the light curve instead of a box transit model. Use the \"ophcurve\" keyword, followed by the minimum and maximum phase, and the phase step, to output model a model phase curve to a file. Use the \"ojdcurve\" keyword, followed by the step-size in JD to output a model curve evaluated in time to a file.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the fixed BLS. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded. If correctlc=1, then the BLS model will be subtracted from all points in the light curve, including those with maskvar <= 0. If omodel=1, the output model file will only include the model evaluated at points with maskvar > 0.\n\nCite Kovacs, G., Zucker, S., Mazeh, T. 2002, A&A, 391, 369 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-changeerror",12) && strlen(c) == 12))  
    {
      listcommands_noexit("-changeerror",p,&s);
      printtostring(&s,"Replace the formal errors in a light curve with the RMS of the light curve.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the RMS calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-changevariable")))
    {
      listcommands_noexit("-changevariable",p,&s);
      printtostring(&s,"Change the variable used for time, magnitude, magnitude uncertainty, or image-id in subsequent commands. First specify what is being changed, and then give the name of the variable which will now fulfill this role. Suppose for example that you have read in the variables mag and mag2 using the -inputlcformat option. After \"-changevariable mag mag2\" is issued, subsequent commands will use mag2 for the magnitudes rather than mag. The variable mag will still exist, if you wish to switch back to using mag for the magnitudes, you should issue the command \"-changevariable mag mag\".\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-chi2",5) && strlen(c) == 5))
    {
      listcommands_noexit("-chi2",p,&s);
      printtostring(&s,"Calculate chi2 per dof for the light curves. The output will include chi2 and the error weighted mean magnitude.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-chi2bin",8) && strlen(c) == 8))
    {
      listcommands_noexit("-chi2bin",p,&s);
      printtostring(&s,"Calculate chi2 per dof after applying a moving mean filter (each point in the light curve is replaced by the average of all points within a range centered on the point) to the light curves. (Note that the light curves passed to the next command are unchanged). Nbin filters are used (with Nbin resulting estimates of chi2 and the error weighted mean). The width of each filter is given by 2.0*bintime (bintime is given in minutes)\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-clip",5) && strlen(c) == 5))
    {
      listcommands_noexit("-clip",p,&s);
      printtostring(&s,"Sigma-clip the light curves using a clipping factor of sigclip. iter is a flag that is either 1 for iterative clipping (performed continuously until no further points are removed), or 0 to not do continuous iterative clipping. To clip for a fixed number of iterations give the \"niter\" keyword followed by the number of iterations to use. By default clipping is done with respect to the mean. To use the median instead provide the \"median\" keyword. The output table will include the number of points that were clipped. Note that points with errors <= 0 or NaN magnitude values will be clipped. If sigclip is <= 0, then sigma clipping is not performed, but points with errors <= 0 or NaN magnitude values will be clipped. By default clipped points will be removed from the light curve. If the \"markclip\" keyword is given, then the points will not be removed, but instead points that would not clipped will have var set to 1, while points that would be clipped will have var set to 0. By default the program will ignore any prior values that may be set in the var variable. If the \"noinitmark\" keyword is given after the variable name, then the input var values will be taken as an initial clipping mask, and only points with var = 1 will be considered in calculating additional points to clip.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-CodyM",6) && strlen(c) == 6))
    {
      listcommands_noexit("-CodyM",p,&s);
      printtostring(&s,"For each light curve, compute the flux-asymmetry statistic M of Cody et al. 2014, AJ, 147, 82 (their Equation 7). M measures whether a light curve is asymmetric with respect to reflection about the median magnitude:\n\n  M = (<d_10%> - d_med) / sigma_d\n\nwhere d_med is the median of the detrended, outlier-filtered light curve, sigma_d is its standard deviation, and <d_10%> is the mean of the combined faintest-decile and brightest-decile magnitude values. For magnitude-valued light curves M moves in the positive direction for dipping signatures (asymmetric toward faint excursions) and in the negative direction for bursting signatures (asymmetric toward bright excursions); a value close to zero indicates a symmetric magnitude distribution. The sign convention is reversed for flux-valued input.\n\nThe statistic is computed as follows. (1) Points with NaN magnitudes, and -- when the \"maskpoints\" keyword is given -- points whose mask variable is <= 0, are rejected. (2) A long-term trend is removed by subtracting a boxcar-mean smoothed version of the light curve; the boxcar has full width trendwindow, in the same units as the time axis. M is only sensitive to asymmetry on timescales shorter than roughly half the light-curve duration, so removing longer trends is necessary. (3) Outliers are rejected at the sigclip-sigma level (default 5). If the optional \"outlierwindow\" keyword is given, outliers are identified on a separate residual formed by subtracting a short-timescale boxcar smooth of full width outlierwindow; this is the two-stage scheme of the paper, in which real variability is removed before outliers are measured, so the genuine dips and bursts that M quantifies are not themselves clipped. If \"outlierwindow\" is omitted, outliers are identified directly on the trend-detrended curve, a simpler single-stage scheme that can clip strong dips or bursts and bias M toward zero. A sigclip value of 0 disables outlier rejection. (4) On the trend-detrended, outlier-filtered curve of N' points, M is evaluated using deciles of round(0.1*N') points each.\n\nThe \"trendwindow\", \"outlierwindow\" and \"sigclip\" parameters may each be given as a fixed value, or as \"var\" followed by the name of a light-curve-list variable, or as \"expr\" followed by an analytic expression, in which case the value is evaluated separately for each light curve.\n\nThe output columns are CODYM_M_N (the statistic), CODYM_d10_N, CODYM_dmed_N, CODYM_sigma_d_N, and CODYM_Npoints_N (the number of points surviving the filtering and outlier rejection), where N is the command number. CODYM_M_N and CODYM_d10_N are reported as NaN when fewer than two points survive, when the light curve is flat (sigma_d = 0), or when the requested deciles would overlap.\n\nCite Cody et al. 2014, AJ, 147, 82 if you use this command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-CodyQ",6) && strlen(c) == 6))
    {
      listcommands_noexit("-CodyQ",p,&s);
      printtostring(&s,"For each light curve, compute the quasi-periodicity statistic Q of Cody et al. 2014, AJ, 147, 82 (their Equation 6). Q assesses how close the light curve is to the photometric noise floor before and after a phase-folded periodic model is subtracted:\n\n  Q = (rms_resid^2 - sigma^2) / (rms_raw^2 - sigma^2)\n\nwhere rms_raw is the standard deviation of the long-term-detrended light curve, rms_resid is the standard deviation of the same curve after subtraction of a phase-folded boxcar-smoothed model at the supplied period, and sigma^2 is the mean of the per-point squared errors over the points used. Q approaches 0 for a strictly periodic light curve (the phase model captures essentially all the variance) and approaches 1 for one with no detectable periodicity (the phase model removes nothing); intermediate values indicate quasi-periodic variability.\n\nThe period source is one of:  \"aov\", \"ls\", \"bls\", \"pdm\", \"ftp\", or \"injectharm\" copy the primary peak period of the most recent corresponding command in the pipeline; \"fix\" period uses a literal value; \"fixcolumn\" reads the period from an output column of a prior command; \"list\" reads it from the input-list file (optionally from a specific column); and \"var\" or \"expr\" evaluate a per-star variable or analytic expression at runtime.\n\nThe statistic is computed as follows. (1) Points with NaN magnitudes, sig <= 0, and -- when the \"maskpoints\" keyword is given -- points whose mask variable is <= 0, are rejected. (2) A long-term trend is removed by subtracting a boxcar-mean smooth of full width trendwindow in time-axis units (Cody used 10 days for CoRoT). (3) rms_raw is taken from the detrended curve. (4) sigma^2 is the mean of the per-point squared errors. (5) The detrended curve is phase-folded to the supplied period; a global phase shift does not affect the circular phase-domain smoother, so the epoch is fixed at the first time-axis value and is not exposed. (6) A smoothed phase model is built by boxcar-averaging the detrended values in the phase domain with full width phasesmooth as a fraction of the period (default 0.25, matching the paper); the smoother wraps circularly at phase 0/1. (7) rms_resid is the standard deviation of (detrended - model). (8) Q is reported per Equation 6.\n\nThe \"trendwindow\" and \"phasesmooth\" parameters each accept a fixed value, or \"var\" followed by the name of a light-curve-list variable, or \"expr\" followed by an analytic expression evaluated per light curve. The period source itself supports per-LC \"var\"/\"expr\" through the same mechanism.\n\nThe output columns are CODYQ_Q_N (the statistic), CODYQ_Period_N (the period used), CODYQ_RMS_raw_N, CODYQ_RMS_resid_N, CODYQ_Sigma_N (= sqrt(sigma^2)), and CODYQ_Npoints_N (the number of points surviving the filtering), where N is the command number. CODYQ_Q_N is reported as NaN when fewer than two points survive, when trendwindow / phasesmooth / period are non-positive or out of range (or, for var/expr/fixcolumn sources, evaluate to invalid values per light curve), or when the Q denominator (rms_raw^2 - sigma^2) is non-positive. The diagnostic columns remain meaningful in the bad-denominator case.\n\nCite Cody et al. 2014, AJ, 147, 82 if you use this command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-converttime",12) && strlen(c) == 12))
    {
      listcommands_noexit("-converttime",p,&s);
      printtostring(&s,"Convert the time system of the light curves. The user must specify \"input\" followed by the input time system (options are \"mjd\" = modified Julian date, \"jd\" = Julian date, \"hjd\" = Helio-centric Julian date, or \"bjd\" = Bary-centric Julian date). The \"bjd\" option is only available if vartools has been linked to the JPL NAIF cspice library (available from http://naif.jpl.nasa.gov/naif/toolkit_C.html). This program uses the convention MJD~=~JD~-~2400000.5 (Note the 0.5!). Conversions between JD and HJD assume that the observations are made at the Earth-Moon Barycenter, and that this position follows an elliptical orbit about the center of the solar system with linear perturbations to the orbital elements. Differences between BJD and HJD are due mostly to the orbits of Jupiter and Saturn (which are ignored for HJD), and can be as large as 4.2 seconds for observations made between 1980 and 2020. If the input time value has a constant subtracted from it, use the \"inputsubtract\" keyword to specify the constant. For example, if the input time is HJD-2400000, one would give \"input hjd inputsubtract 2400000\". One can optionally specify whether the input JD values have been calculated directly from UTC without accounting for leap-seconds (\"inputsys-utc\", which is the default, and is typically the case if one is using the JD values given in the image headers from most ground-based observatories), or if the time was converted to TDB (barycentric dynamical time, i.e. corrections have been made for leap-seconds) before converting to JD (\"inputsys-tdb\"). In the year 2011 there is approximately a one minute difference between the two systems. The cspice library is necessary to handle TDB. The user must then specify \"output\" followed by the output time system to use. If a constant value should be subtracted from the output times use the \"outputsubtract\" keyword followed by the constant. One may also specify whether the output system should be UTC or TDB based (by default the input system is assumed). If converting to/from HJD or BJD the user must also indicate the source for the RA/DEC coordinates of the target. This can either be \"list\" (in which case the values are taken from the input-list, either from the next available column, or from the user-specified column), \"fix\" followed by the ra and dec values (in degrees) given on the command line, \"expr\" follwed by analytic expressions to evaluate to determine the RA and Dec coordinates, \"perJD expr\" to provide expressions that will evaluate to a different RA and Dec to use for each observation in the light curve, or \"perJD fromlc\" to provide two columns to read the RA and Dec values from the light curve. The epoch may optionally be specified as well, the default is 2000.0. The user may also specify a proper-motion for the target by giving the \"ppm\" keyword and the source for those values. The values are assumed to be in units of mas per year. If for some reason a different radec or ppm was used in determining the input time values (e.g. if the input HJD was calculated for a given image assuming the coordinates of the center of the field, but one wishes to output BJD for the coordinates of a specific star in the field) one may use the \"input-radec\" and \"input-ppm\" keywords. Conversions to/from HJD or BJD assume that the source is infinitely far away and that the observations are made from the surface of the Earth. We do not account for the Shapiro or Einstein time-delays in converting to BJD. See \"Eastman, Siverd, and Gaudi, 2010, PASP, 122, 935\" for an illuminating discussion of time-conversions. Conversions to/from TDB or BJD require JPL NAIF \"kernel\" files which store ancillary time/solar-system data. These include an ephemeris file to determine the position of the Earth with respect to the Solar System Barycenter (e.g. ftp://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de421.bsp), a leap-second file (e.g. ftp://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0009.tls or a later one if available), and a planetary physical data file used to determine the location of the observer with respect to the center of the Earth in the J2000.0 inertial frame (e.g. ftp://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00009.tpc). The files can either be specified on the command-line (with the \"ephemfile\" etc. keywords) or one can set environment variables giving the path to these files (the variables are CSPICE_EPHEM_FILE, CSPICE_LEAPSEC_FILE and CSPICE_PLANETDATA_FILE respectively). Finally you may specify the observatory or the latitude/longitude/altitude (or X, Y, Z coordinates relative to the center of the Earth in the J2000 frame) where the observations were made (if not specified, then the center of the Earth is assumed; this can introduce up to a 21 millisecond error in the BJD correction). To specify an observatory provide the \"observatory\" keyword followed by the code for the observatory. To see a list of the codes use \"observatory show-codes\". To give latitude/longitude/altitude values use the \"coords\" keyword, and then either use \"fix\" to specify the values on the command-line, \"list\" to read the values from the input-list, \"expr\" to evaluate analytic expressions provided on the command line to determine the values to use for each light curve, \"fromlc\" to read the values from the indicated columns in the light curves (necessary if one is processing light curves containing data from multiple sites), or \"lcexpr\" to evaluate analytic expressions provided on the command line to determine the values to use for each data point in each light curve. To specify the X/Y/Z values use \"coords xyz\" followed by \"fix\", \"list\", \"expr\", \"fromlc\", or \"lcexpr\". This command has an internal precision for conversions near J2000.0 of approximately 0.1 milliseconds.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-copylc")))
    {
      listcommands_noexit("-copylc",p,&s);
      printtostring(&s,"Make Ncopies copies of the current light curve. These will each be processed by VARTOOLS starting with the command following this -copylc command. Data in the output ascii table for commands preceeding the -copylc command will also be replicated for the light curve copies. Any files output by preceeding VARTOOLS commands will not be replicated. The suffix \"_copy$copycommandnum.$copynum\" will be appended to each name, where $copycommandnum is the -copylc command which created the copy (in case there are multiple -copylc commands given) and $copynum indicates which copy this is (from 0 to Ncopies-1). The -copylc command cannot be used with the -readall option.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-decorr",7) && strlen(c) == 7))
    {
      listcommands_noexit("-decorr",p,&s);
      printtostring(&s,"Decorrelate the light curves against specified signals. The signals are either global signals (e.g. the airmass) that are input in separate files (with the format: JD signal_value or the format: stringid signal_value if the -matchstringid option was set), or are light curve specific signals (e.g. the sub-pixel position) that are input as additional columns in the light curves. correctlc is a flag that is 0 or 1, if the value is 1 then the light curves passed to the next command will be decorrelated, if the value is 0 then resulting chi2 from decorrelation and the decorrelation coefficients will be output to the table, but the light curves themselves will not be decorrelated. zeropointterm is a flag that is 0 or 1, if the value is 1 then a zeropoint term is included in the decorrelation, if it is 0 then no such term is included. subtractfirstterm is a flag that is 0 or 1, if the value is 1 then the light curves are decorrelated against the signal minus the first signal value (this is useful if one is decorrelating against the JD, for example, in which case one would decorrelate against JD - JD0 where JD0 is the first JD in the light curve), if it is 0 then the light curves are decorrelated against the signal without subtracting the first term. Nglobalterms is the number of global files. globalfile1...globalfileN or the names of those files, order1...orderN are the orders of the polynomials used to decorrelate each signal (each must be greater than 0). Nlcterms is the number of light curve specific signals. The columns of these signals are given by lccolumn1...lccolumnN. The orders of the polynomials are given by lcorder1...lcorderN. omodel is a flag set to 1 or zero that can be used to output the model for the light curve, the output directory is then given in modeloutdir, the suffix \".decorr.model\" will be appended to the filename.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-dftclean",9) && strlen(c) == 9))
    {
      listcommands_noexit("-dftclean",p,&s);
      printtostring(&s,"Compute the DFT power spectrum of the light curve and optionally apply the clean algorithm (Roberts et al. 1987) to it. nbeam is the number of points per 1/T frequency element to include in the power spectrum. Use \"maxfreq\" to set the maximum frequency to maxf. The default value for the maximum frequency is 1/(2*min_time_separation). Use \"outdspec\" to output the dirty power spectrum, the suffix \".dftclean.dspec\" will be appended to the name of the output file. Use \"finddirtypeaks\" to find the top Npeaks peaks in the dirty power spectrum. By default 5sigma iterative clipping is used in calculating the SNR of a peak. To change this use \"clip\" followed by the new sigma-clipping value and 1 to do iterative clipping or 0 to not do iterative clipping. Use \"outwfunc\" to output the window function, with the suffix \".dftclean.wfunc\". Use \"clean\" to apply the clean algorithm to the power spectrum. Please cite Roberts, D.H., Lehar, J., and Dreher, J.W. 1987, AJ, 93, 4 if you use this algorithm. To use clean you must specify the gain which is a value between 0.1 and 1 (with lower values giving slower convergence). The procedure will continue to clean the spectrum until the last peak is less than SNlimit times the noise. Use \"outcbeam\" to output the clean beam which is convolved with the deconvolved spectrum to produce the final clean power spectrum. The suffix for the clean beam file is \".dftclean.cbeam\". Use \"outcspec\" to output the clean power spectrum, the suffix is \".dftclean.cspec\". Finally use \"findcleanpeaks\" to find the top Npeaks peaks in the clean power spectrum. By default the SNR values output by one of the find commands will be determined on the power spectrum, and will be defined as (peak~-~ave)/std. To use the amplitude spectrum rather than the power spectrum give the option \"useampspec\". To output the average and standard deviation of the spectrum before and after clipping, in addition to the final SNR value, use the option \"verboseout\".\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the periodogram. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nThis routine uses the FDFT algorithm by Kurtz 1985, MNRAS, 213, 773 to compute the DFT.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-difffluxtomag",14) && strlen(c) == 14))
    {
      listcommands_noexit("-difffluxtomag",p,&s);
      printtostring(&s,"Convert light curves from ISIS differential flux into magnitudes. In this case a light curve list must be used, and the reference magnitudes of the stars (after aperture correction) should be given as an additional column in the light curve list. Use the \"magcolumn\" keyword to specify the column, by default it will be the next available column. mag_constant is the magnitude of a source with a flux of 1 ADU, offset is an additive constant to apply to the output light curves. This command does not yield any output to stdout, you must explicitey call -rms or -chi2 if you want statistics.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-drwfit",7) && strlen(c) == 7))
    {
      listcommands_noexit("-drwfit",p,&s);
      printtostring(&s,"Fit a damped-random-walk (DRW) model directly to a light curve by maximum likelihood. The DRW is the continuous-time first-order autoregressive (CAR(1)) / Ornstein-Uhlenbeck process. Equivalently, it is a Gaussian process with a Matern-1/2 (exponential) covariance kernel. See, for example, Kelly, Bechtold and Siemiginowska 2009, ApJ, 698, 895, who used this to study AGN variability. Their Equation 1 gives:\n\n  dX(t) = -(1/tau) X(t) dt + sigma_K sqrt(dt) eps(t) + b dt\n\nwhere tau is the relaxation (damping) time-scale, sigma_K is the SDE driving-noise amplitude (units mag * day^(-1/2) in Kelly's convention), eps(t) is unit-variance Gaussian white noise, and the long-term mean of X is mu = b * tau. The autocovariance is C(dt) = sigma_long^2 * exp(-|dt| / tau), so the long-term magnitude standard deviation is sigma_long = sigma_K * sqrt(tau / 2), and the asymptotic structure function is SF_inf = sqrt(2) * sigma_long. The output column DRWFIT_SIGMA_N reports sigma_long (the MacLeod 2010 convention, in magnitudes), matching what -structurefunction emits, so the two commands are directly comparable on the same light curve. To convert to Kelly's sigma_K use sigma_K = sigma_long * sqrt(2 / tau) (MacLeod et al. 2010, ApJ, 721, 1014, footnote 8).\n\nThe likelihood is evaluated via the Kelly 2009 state-space recursion (their Equations 6-13):\n\n  x*_i    = x_i - mu                                       (Eq. 7)\n  x_hat_0 = 0                                              (Eq. 8)\n  Omega_0 = sigma_long^2                                   (Eq. 9)\n  a_i     = exp(-(t_i - t_{i-1}) / tau)                    (Eq. 12)\n  K_i     = Omega_{i-1} / (Omega_{i-1} + sig_meas_{i-1}^2)\n  x_hat_i = a_i * (x_hat_{i-1} + K_i * (x*_{i-1} - x_hat_{i-1}))   (Eq. 10)\n  Omega_i = sigma_long^2 * (1 - a_i^2) + a_i^2 * Omega_{i-1} * (1 - K_i)   (Eq. 11)\n  -2 ln L = sum_i [ ln(2 pi (Omega_i + sig_meas_i^2)) + (x*_i - x_hat_i)^2 / (Omega_i + sig_meas_i^2) ]   (Eq. 6)\n\nEach likelihood evaluation is O(N) -- no matrix inversion -- so the fit is fast even for long light curves. This direct-likelihood method is substantially more accurate than fitting a DRW to the structure function (-structurefunction fitDRW), especially for tau recovery on short baselines, as quantified in MacLeod 2010 Section 4.2 and Kelly 2009 Section 3.1. The minimiser is a downhill simplex (Nelder-Mead) on (log sigma_long, log tau) (or jointly (log sigma_long, log tau, mu) when fitting the mean).\n\nThe long-term mean is handled by the \"mean\" keyword (default \"mean fit\"):\n\n  \"mean fit\"       -- fit mu jointly with sigma_long and tau (3-parameter amoeba).\n  \"mean fix\" <m>   -- hold mu at a fixed value (or per-light-curve var/expr source). 2-parameter amoeba on (sigma_long, tau).\n  \"mean subtract\"  -- subtract the weighted mean of the light curve before fitting. The fitted mu is meaningless and reported as NaN.\n\nInitial guesses for the amoeba are derived from the light curve unless the user supplies \"sigma0\" (= sigma_long_init), \"tau0\", and/or \"mean0\". Default heuristics: sigma_long from sqrt(max(Var_LC - <sig_meas^2>, 0)) floored at a small positive value; tau from 0.1 * T_baseline (the central decile of MacLeod 2010's empirical tau / T_LC distribution for S82 quasars); mu from the weighted mean. The \"sigma0\", \"tau0\" and \"mean0\" parameters each accept a fixed value or a per-light-curve var/expr source.\n\nTwo likelihood-ratio quality indicators (see for example MacLeod et al. 2010, their Section 3.1) are emitted as scalar output columns. The first compares the best-fit DRW to the pure-measurement-noise limit; the second compares it to the tau -> infinity limit:\n\n  DRWFIT_DLNL_NOISE_N = ln L_best - ln L_{sigma_long -> 0}\n  DRWFIT_DLNL_INF_N   = ln L_best - ln L_{tau         -> inf}\n\nThe sigma_long -> 0 limit has a closed form (the Gaussian white-noise likelihood at the analytic best-fit mu_weighted = weighted mean). The tau -> inf limit is evaluated numerically by running the recursion at tau_eff = 1e6 * T_baseline with the best-fit (sigma_long, mu), holding sigma_long fixed. DRWFIT_DLNL_NOISE_N being large and positive means the DRW likelihood exceeds the pure-measurement-noise likelihood (a small or negative value suggests the data are well described by uncorrelated noise alone); DRWFIT_DLNL_INF_N being large and positive means the likelihood drops as tau is taken to infinity (so the data place an upper bound on tau, rather than a runaway tau fit hitting the search limit). The choice of any acceptance threshold is left to the user. Both indicators are emitted unconditionally.\n\nAfter the fit converges, two predictions of the latent DRW process can be evaluated at every observation time and used downstream. The forecast prediction x_hat_minus_i is the prior mean from the forward Kalman filter, conditional on observations 0..i-1 only -- what the recursion expects before seeing observation i. The smoothed prediction x_smoothed_i is the posterior mean of the latent process conditional on the entire light curve (forward filter followed by a Rauch-Tung-Striebel backward pass). The smoothed prediction is closer to the data at each observation, since it uses information from observations after t_i as well as before; the forecast is what was actually predicted in real time. Both are emitted on the magnitude scale (i.e. with the fitted mu added back in, or the pre-subtracted weighted mean restored when \"mean subtract\" was selected).\n\nGive the \"save\" keyword followed by an output directory outdir to write a per-light-curve auxiliary file outdir/<lcname>.drwfit with eight whitespace-separated columns: t, x, sig_meas, x_hat_fwd (forecast model on the magnitude scale), Omega_fwd (forecast variance, centered), chi_fwd (standardized forecast residual (x*_i - x_hat_minus_i) / sqrt(Omega_i + sig_meas_i^2)), x_smoothed (smoother model on the magnitude scale), and Omega_smoothed (smoother variance). Points that were filtered out (NaN magnitude / non-positive sig_meas / failed maskpoints) appear as a row with their original t / x / sig_meas and NaN in the five model columns, so the user can see which observations were dropped.\n\nGive the \"correctlc\" keyword followed by \"smoothed\" or \"forecast\" to subtract the chosen model from the light curve's magnitudes in place before passing it to the next command. The result is a residual light curve (zero-mean in expectation) where the DRW signal has been removed. Choose \"smoothed\" when the goal is to remove the latent process and leave residuals for a downstream search; choose \"forecast\" when you want the one-step-ahead residuals (which are the standardized residuals divided by sqrt(Omega + sig_meas^2) -- i.e. the innovations of the Kalman filter on the magnitude scale).\n\nGive the \"modelvar\" keyword followed by \"smoothed\" or \"forecast\" and a variable name modelvarname to store the chosen model in a per-light-curve vector variable that can be referenced by subsequent commands (-expr, -o output, etc.). The variable is created on first use if it does not already exist, and is filled with NaN at filtered-out points and at all indices when the fit fails to converge. Note that \"correctlc\" and \"modelvar\" are independently selectable -- you can correctlc with one model kind while exposing the other in a variable for diagnostic plotting.\n\nOutput columns: DRWFIT_SIGMA_N (sigma_long, MacLeod magnitudes), DRWFIT_TAU_N (damping time-scale, in the time-axis units of the input light curve), DRWFIT_MU_N (fitted long-term mean; NaN when \"mean subtract\" was selected), DRWFIT_LNL_N (best-fit ln L), DRWFIT_DLNL_NOISE_N, DRWFIT_DLNL_INF_N, and DRWFIT_CONVERGED_N (1 if the amoeba converged within tolerance and the fitted parameters are finite and positive, 0 otherwise). All scalars are reported as NaN / 0 when the light curve has fewer than 3 surviving points after the NaN / non-positive-sigma / maskpoints filter, when the amoeba fails to converge, or when the fitted parameters are non-finite.\n\nThe time axis of the light curve will be sorted if the input is not already sorted. Points with NaN magnitudes or non-positive sig_meas are dropped silently. Use the \"maskpoints\" keyword and provide the name of a vector to additionally mask out points; points with maskvar > 0 are kept, others are excluded.\n\nCite Kelly, Bechtold and Siemiginowska 2009, ApJ, 698, 895 and MacLeod et al. 2010, ApJ, 721, 1014 if you use this command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-ensemblerescalesig",19) && strlen(c) == 19))
    {
      listcommands_noexit("-ensemblerescalesig",p,&s);
      printtostring(&s,"Transform the magnitude uncertainties by e_mag~-->~sqrt(a*e_mag*e_mag~+~b). The parameters 'a' and 'b' are determined by fitting a linear relation between (expected~rms)^2 and (chi2/dof)*(expected~rms)^2 for all light curves. The result of this transformation is that chi2 per dof is distributed about unity. Outliers in the distribution are clipped during the fitting using a clipping factor of sigclip. This routine requires a list of light curves. If this command is invoked, then all light curves will be read into memory. The output will include the average rescale factor for each light curve (taken to be sqrt(chi2_after/chi2_before).\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the chi2/dof and expected~rms. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nSee also the -rescalesig command which does a sigma-rescaling on a light curve-by-light curve basis.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-expr")))
    {
      listcommands_noexit("-expr",p,&s);
      printtostring(&s,
"Evaluate an analytic expression. The argument to this command is an equality, "
"with the left-hand-side being the name of a variable to update, and the "
"right-hand-side being an analytic expression. See \"vartools -functionlist\" "
"for the allowed syntax.\n\n"
"Variable types on the left-hand-side:\n\n"
"By default (no keyword), a new left-hand-side variable is created as a "
"light-curve vector with one value per observation. The optional keywords "
"\"listvar\", \"scalar\", and \"const\" change the type of the created variable:\n\n"
"  -expr var=expression\n"
"      Default. Creates 'var' as a per-observation light-curve vector. The "
"right-hand-side is evaluated once per observation in the light curve.\n\n"
"  -expr listvar var=expression\n"
"      Creates 'var' as a per-star variable (one value per light curve in the "
"input list). The right-hand-side is evaluated once per star. If the expression "
"references light-curve vectors (e.g. 'mag', 't'), the value at the first "
"observation (index 0) is used. Array indexing on the right-hand-side "
"(e.g. 'mag[4]') can be used to access other observations. The len() function "
"can also be used (e.g. 'len(mag)' gives the number of points). The resulting "
"value persists and can be referenced in subsequent commands for all light "
"curves. Square-bracket indexing on the left-hand-side is ignored for listvar "
"variables since they are scalars per star, not arrays.\n\n"
"  -expr scalar var=expression\n"
"      Creates 'var' as a per-thread scalar. Similar to listvar but indexed by "
"thread rather than by light-curve index. If the variable already exists with a "
"different type (e.g. as a per-star or per-observation variable), its existing "
"type is preserved. The same evaluation rules as listvar apply: light-curve "
"vectors on the right-hand-side are evaluated at observation index 0.\n\n"
"  -expr const var=expression\n"
"      Creates 'var' as a global constant (single scalar value). The "
"right-hand-side should ideally be a constant expression or involve only other "
"constants. The expression is evaluated once per light curve (overwriting the "
"same value each time), so if it references light-curve data, the value from "
"the last processed light curve will persist. Nondeterministic functions such "
"as rand() or gauss() will produce a different value for each light curve, "
"with only the last value retained.\n\n"
"For all types, if the variable on the left-hand-side already exists, its "
"existing type is preserved regardless of the keyword used.\n\n"
"The optional \"outputcolumn\" keyword (only valid when \"listvar\", "
"\"scalar\", or \"const\" was given) exposes the LHS variable's "
"computed value as a column in the result table.  The column is named "
"Expr_<varname>_<command-index>, e.g. 'Expr_avg_2' for the third "
"command in '-expr listvar avg=mean(mag) outputcolumn'.  This is "
"equivalent to chaining a separate -print command after the -expr but "
"keeps the command index unchanged.  An error is raised at parse time "
"if 'outputcolumn' is given without 'listvar'/'scalar'/'const' "
"(the value would otherwise be per-observation, not a single column).\n\n"
"Note that variables which appear on the right-hand-side can be the name of a "
"vector which is read-in from the light curve and set using the -inputlcformat "
"option, a scalar or vector created by another command (e.g. the fitting "
"parameters, or the output model vector, created by the -linfit command), or "
"any output parameter from a previously executed command (these latter "
"variables have the names of the output columns which can be found by running "
"vartools with the -headeronly command. Note that any leading numbers or '_' "
"characters are removed; also any character that is not a digit, a letter, or "
"a '_' in the header name will be replaced with a '_' in its variable name "
"equivalent. For example if the header name is '2_STATS_mag_PCT20.00_0' its "
"variable name would be 'STATS_mag_PCT20_00_0', where the leading '2_' is "
"removed, and the '.' is replaced with a '_'). The left-hand-side of the "
"equality cannot be a variable associated with an output column.\n\n"
"Square-bracket indexing on the left-hand-side (for per-observation "
"light-curve vectors only):\n\n"
"Use square brackets '[]' after the variable name on the left-hand-side to "
"update only a subset of the components of the vector. Within the square "
"brackets you can either specify a single index value (indexed starting from "
"0), an expression that evaluates to a single index value, a range of indices "
"(using a ':' to distinguish between the first index and the last index to "
"operate on) or an expression that evaluates to a vector, in which case only "
"components where the resulting vector has a value > 0 will be updated. "
"Examples of each of these are as follows:\n\n"
"1: '-expr mag[0]=5.0' would set the magnitude value for the first observation "
"in the light curve to 5.0, and would not affect any of the other components in "
"the light curve.\n\n"
"2: '-expr mag[i+2]=5.0' would set the magnitude value for the observation "
"indexed by 'i+2' (if 'i' is a scalar variable, if it is a light curve vector "
"it would be treated as in example 8 below) to 5.0.\n\n"
"3: '-expr mag[len(mag)-2]=5.0' would set the magnitude value for the second "
"to last observation to 5.0. Note that len(mag) returns the length of the "
"magnitude vector, and due to indexing from zero, len(mag)-1 is the index of "
"the last point in the vector.\n\n"
"4: '-expr mag[0:2]=5.0' would set the magnitude values for the first and "
"second observations in the light curve to 5 (note that here we follow the "
"python convention where the upper index in the range is not itself included, "
"so mag[0:2] corresponds to mag[0] and mag[1]).\n\n"
"5: '-expr mag[:5]=5.0' would set the magnitude values for the first five "
"observations in the light curve to 5.\n\n"
"6: '-expr mag[5:]=5.0' would set the magnitude values for all but the first "
"five observations to 5.0.\n\n"
"7: '-expr mag[(t>25.0)&&(t<30.0)]=5.0' would set the magnitude values for "
"any points with 25 < t < 30.0 to 5.0.\n\n"
"8: '-expr mag[t-25.0]=5.0' would set the magnitude values for any points "
"with t > 25 to 5.0.\n\n");
      commandfound = 1;
    }
#ifdef _HAVE_GSL
  if(all == 1 || !strcmp(c,"-FFT"))
    {
      listcommands_noexit("-FFT",p,&s);
      printtostring(&s,"Compute the Fast Fourier Transform on a vector. The names of existing light curve variables to use as the real and imaginary components of the vector to transform should be given for input_real_var and input_imag_var, respectively. If the term \"NULL\" is used for either of these variables, then a vector of zeros will be used in its place. The real and imaginary components of the output inverse transform will be stored in the light curve variables given by output_real_var and output_imag_var, respectively. If either term is \"NULL\" then that component will not be saved. This command uses the GNU Scientific libary function gsl_fft_complex_forward() to perform the transform.\n\n");
      printtostring(&s,"Note that, following the GNU Scientific Library convention, the data in the input (time-domain) vectors z and the output (frequency-domain) vectors x = FFT(z) have the following layout, where Delta is the assumed time-step between subsequent points in the time-series:\n");
      printtostring(&s,"index    z               x = FFT(z)\n"
"0        z(t = 0)        x(f = 0)\n"
"1        z(t = 1)        x(f = 1/(N Delta))\n"
"2        z(t = 2)        x(f = 2/(N Delta))\n"
".        ........        ..................\n"
"N/2      z(t = N/2)      x(f = +1/(2 Delta),-1/(2 Delta))\n"
".        ........        ..................\n"
"N-3      z(t = N-3)      x(f = -3/(N Delta))\n"
"N-2      z(t = N-2)      x(f = -2/(N Delta))\n"
"N-1      z(t = N-1)      x(f = -1/(N Delta))\n");
	printtostring(&s,"\nWhen N is even the location N/2 contains the most positive and negative frequencies +1/(2 Delta), -1/(2 Delta). If N is odd then the structure of the table still applies, but N/2 does not appear.\n\n");
      commandfound = 1;
    }
#endif
  if(all == 1 || (!strncmp(c,"-findblends",11) && strlen(c) == 11))
    {
      listcommands_noexit("-findblends",p,&s);
      printtostring(&s,"Use this routine to find variability blends. The routine operates by matching a list of potential variables to a list of light curves. For each potential variable, the flux amplitude of all matching light curves will be measured and the one with the highest amplitude will be chosen. The name and flux amplitude of the highest amplitude light curve are included in the output statistics table. If this routine is used, light curves must be read from an input list with x and y coordinates given as additional columns in the list file (i.e. you must use \"-l\" for input rather than \"-i\"), this will be used as the list of potential variables. By default the x and y values will be taken from the next available columns in the input list, use the \"xycol\" keyword to specify the columns. matchrad is the matching radius used to match stars that are possibly blended. If \"radec\" is specified, then matchrad is given in arcseconds and the x and y coordinates are ra/dec in degrees, if \"radec\" is not specified then rectangular matching will be used. Use the \"fix\", \"list\" or \"fixcolumn\" keywords to specify the source for the periods to use for each potential variable. If \"fix\" is given then the periods for all potential variables are set to the listed value. If \"list\" is given then the periods should be included as an additional column in the input list file (by default it will be taken from the next available column, use the \"column\" keyword to specify the column). If \"fixcolumn\" is given then the period for each potential variable in the list will be set to an arbitrary previously computed statistic by giving the name or number of the output column as seen with the -header or -numbercolumns options. By default the list of potential variables will be matched to itself. If, however, \"starlist\" is specified, then the list of potential variables will be matched to the list contained in the file starlistfile. The first three columns in this file are the light curve name, and the x and y coordinates. Use \"zeromag\" to specify the zero-point magnitude for converting magnitudes into fluxes, the default value is 25.0. If you do not wish to convert from magnitudes into fluxes (e.g. if the input light curves are already in flux units), use \"nofluxconvert\", make sure you know what you're doing then when you use this option. The amplitude of the light curves are taken to be the peak-to-peak amplitude of a fourier series fit to the light curve with period P. If the period is less than or equal to zero then the amplitude will be measured by fitting the fourier series to the unphased light curve (i.e. the period will be set equal to the total duration of the light curve). Use \"Nharm\" to specify the number of harmonics to include in the Fourier series (if it is 0 then only a sinusoid will be fit, the default value is 2). You can output the names and flux amplitudes of all stars matching to each potential variable by using \"omatches\" and giving the name of the file to output this information to.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-fluxtomag",10) && strlen(c) == 10))
    {
      listcommands_noexit("-fluxtomag",p,&s);
      printtostring(&s,"Convert light curves from flux into magnitudes. mag_constant is the magnitude of a source with a flux of 1 ADU, offset is an additive constant to apply to the output light curves. This command does not yield any output to stdout.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-GetLSAmpThresh",15) && strlen(c) == 15))
    {
      listcommands_noexit("-GetLSAmpThresh",p,&s);
      printtostring(&s,"This routine determines the minimum amplitude that a light curve could have and still be detected at a given period (which is either specified in the input list, or taken from the last LS command) with a LS~log(formal~false~alarm~probability)~<~thresh. The light curve signal is calculated by fitting a fourier series at the period of the light curve with Nharm harmonics and Nsubharm subharmonics if \"harm\" is specified, or it is read in from a file if \"file\" is specified. If reading the signal from a file, listfile is a file with two columns of the form: signal_file signal_amp, with one line for each light curve being operated on. Each signal file should contain the signal magnitude in the third column, signal_amp is the amplitude in magnitudes of the signal (this is to allow for cases where the signal amplitude is greater than just the max observed signal magnitude minus the min observed signal magnitude, e.g. if the signal comes from fitting a fourier series to the light curve at a different period from the one used to do the ls selection). To calculate the minimum amplitude, the signal is subtracted it from the light curve and re-added after scaling it by a number. minP is the minimum period that would be searched (this is needed since it sets the false alarm probability scale). The output is the minimum factor by which the signal could be scaled and still be detectable together with the minimum peak-to-peak amplitude. Note that by default the Generalized Lomb-Scargle periodogram is assumed to be used for this command. If you wish the threshhold to be computed for the traditional Lomb-Scargle periodogram, then you should give the \"noGLS\" keyword.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-if")) || (!strcmp(c,"-elif")) || (!strcmp(c,"-else")) || (!strcmp(c,"-fi")))
    {
      listcommands_noexit("-if",p,&s);
      printtostring(&s,"Make execution of commands conditional upon the evaluation of an expression. If the expression evaluates as 0 the commands following \"-if <expression>\" and preceding the next \"-elif\", \"-else\" or \"-fi\" statement will not be executed, if it evaluates as a number different from 0 when cast to an integer the commands will be executed. The \"-elif <expression>\" and \"-else\" constructs may also be used to provide a set of commands to be executed in case the expressions associated with previous \"-if\" and \"-elif\" statements have not yet evaluated as true. The construct may be terminated with the \"-fi\" statement. Nested \"-if\", \"-elif\", \"-else\", \"-fi\" constructs are allowed. Any conditional constructs that are not explicitely terminated with \"-fi\" are assumed to be terminated after the last command given on the command-line. CAUTION: conditional constructs are ignored by commands which process all light curves simultaneously (e.g. -SYSREM or -findblends) as well as by the -savelc and -restorelc commands.\n\n");
      commandfound = 1;
    }
#ifdef _HAVE_GSL
  if(all == 1 || !strcmp(c,"-IFFT"))
    {
      listcommands_noexit("-IFFT",p,&s);
      printtostring(&s,"Compute the inverse Fast Fourier Transform on a vector. The names of existing light curve variables to use as the real and imaginary components of the vector to transform should be given for input_real_var and input_imag_var, respectively. If the term \"NULL\" is used for either of these variables, then a vector of zeros will be used in its place. The real and imaginary components of the output inverse transform will be stored in the light curve variables given by output_real_var and output_imag_var, respectively. If either term is \"NULL\" then that component will not be saved. This command uses the GNU Scientific libary function gsl_fft_complex_inverse() to perform the transform.\n\n");
      printtostring(&s,"Note that, following the GNU Scientific Library convention, the data in the input (frequency-domain) vectors x and the output (time-domain) vectors z = IFFT(x) have the following layout, where Delta is the assumed time-step between subsequent points in the time-series:\n");
      printtostring(&s,"index    z               x = FFT(z)\n"
"0        z(t = 0)        x(f = 0)\n"
"1        z(t = 1)        x(f = 1/(N Delta))\n"
"2        z(t = 2)        x(f = 2/(N Delta))\n"
".        ........        ..................\n"
"N/2      z(t = N/2)      x(f = +1/(2 Delta),-1/(2 Delta))\n"
".        ........        ..................\n"
"N-3      z(t = N-3)      x(f = -3/(N Delta))\n"
"N-2      z(t = N-2)      x(f = -2/(N Delta))\n"
"N-1      z(t = N-1)      x(f = -1/(N Delta))\n");
	printtostring(&s,"\nWhen N is even the location N/2 contains the most positive and negative frequencies +1/(2 Delta), -1/(2 Delta). If N is odd then the structure of the table still applies, but N/2 does not appear.\n\n");
      commandfound = 1;
      commandfound = 1;
    }
#endif
  if(all == 1 || (!strncmp(c,"-Injectharm",11) && strlen(c) == 11))
    {
      listcommands_noexit("-Injectharm",p,&s);
      printtostring(&s,"Inject a harmonic series into the light curves. The harmonic series has the form:\n\n\tA_1*cos(2*pi*(t/P~+~phi_1))\n\t\t+~sum_{k=2}^{Nharm+1}~A_k*cos(2*pi*(t*k/P~+~phi_k))\n\t\t+~sum_{k=2}^{Nsubharm+1}~Asub_k*cos(2*pi*(t/k/P~+~phisub_k))\n\nThe period for the series is either specified for each light curve in the list file (use \"list\", by default it will be taken from the next available column, though the user may optionally specify the column with the \"column\" keyword), it is fixed to a particular value for all light curves (use \"fix\"), it is generated randomly either from a uniform distribution (use \"rand\") or from a uniform log distribution (use \"logrand\"), or the frequency is generated from a uniform distribution (use \"randfreq\") or from a uniform log distribution (use \"lograndfreq\"). Specify the number of harmonics, and then for each harmonic specify how the amplitude and phase of that harmonic is to be generated. Note that the fundamental period in this case corresponds to harmonic 1, so for Nharm=0 there must be one set of amplitude/phase commands, for Nharm=1 there are two sets, etc. amplist, ampfix, amprand and amplogrand specify whether the amplitude for the harmonic is specified as a column in the light curve list file, or if it is fixed to a particular value for all light curves, or if it is randomly generated from a uniform or uniform log distribution. You may optionally specify \"amprel\" after the amplitude command to make the specified amplitude of this harmonic to be relative to the amplitude of the fundamental mode (i.e. the input is R_i1~=~A_i/A_1 rather than A_i). This would be used, for example, if one wishes to simulate a specific signal form (say a Cepheid) but with a random over-all amplitude. phaselist, phasefix and phaserand specify whether the phase of the harmonic is specified as a column in the light curve list file, or if it is fixed to a particular value for all light curves, or if it randomly generated from a uniform distribution between 0 and 1. The phase is the phase at time t=0. If the optional \"phaserel\" term is given then the phase for the harmonic will be relative to the phase of the fundamental (i.e. the input is phi_k1~=~phi_k~-~k*phi_1 rather than phi_k). Then specify the number of sub-harmonics and list how the amplitudes and phases for each sub-harmonic are to be generated (periods k*P with k=2...Nsubharm+1). omodel is a flag that is either 1 or 0 depending on whether or not the model light curve will be output, if it is 1 then the output directory is given in modeloutdir, the suffix \".injectharm.model\" will be appended to the filename.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-Injecttransit",14) && strlen(c) == 14))
    {
      listcommands_noexit("-Injecttransit",p,&s);
      printtostring(&s,"Inject a Mandel-Agol transit model into the light curve. The source for the following parameters must be given: period in days (or freq in 1/day), radius of the planet in jupiter radii, mass of the planet in jupiter masses, phase of the transit at time T=0 (phase = 0 corresponds to transit center), sin_i of the transit, e/omega (omega in degrees) or h/k=esinomega/ecosomega, mass of the star in solar masses, radius of the star in solar radii and the limb darkening coefficients. Each parameter can either be specified as a column in the input list (use the *list keywords, by default it will be taken from the next available column, use the \"column\" keyword to specify the column), fixed to a specific value given on the command line (use the *fix keywords), or set to the value of an analytic expression (use the *expr keywords). In some cases the parameter can be generated from a uniform random or uniform log random distribution. If the \"sinirand\" keyword is used then sin_i is drawn from a uniform orientation distribution with the constraint that there must be a transit (for a circular orbit this corresponds to cos(i) being uniform between 0 and (Rstar~+~Rp)/a). The \"dilute\" keyword can optionally be specified. If it is then the transit signal is scaled by the value dilute. omodel is a flag that is either 1 or 0 depending on whether or not the model light curve will be output, if it is 1 then the output directory is given in modeloutdir, the suffix \".injecttransit.model\" will be appended to the filename.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-Jstet",6) && strlen(c) == 6))
    {
      listcommands_noexit("-Jstet",p,&s);
      printtostring(&s,"Calculate Stetson's J statistic, L statistic and the Kurtosis of each light curve. The timescale is the time in days (the unit of the light curve times) that distinguishes between \"near\" and \"far\" observations.\n\nThe second argument selects how the (sum(weights) / weight_max) rescaling is computed:\n\n   dates_file -- the dates file should contain JDs for all possible observations in the first column; weight_max is computed once from that schedule and applied to every LC. This is the historical vartools default and is useful when comparing LCs WITHIN A SINGLE SURVEY (a star missing from many images is penalised vs. one in every image). It silently misbehaves when LCs come from surveys with different sampling.\n\n   \"skipnormalize\" -- skip the rescaling entirely and output Stetson's ORIGINAL J and L (i.e. J = sum_k w_k * sign(P_k) * sqrt(|P_k|) / sum_k w_k and L = J * Kurtosis). Use this when comparing LCs across different surveys / cadences, or when you simply want the textbook definition.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nCite Stetson, P.B. 1996, PASP, 108, 851 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-harmonicfilter")
     || (!strncmp(c,"-Killharm",9) && strlen(c) == 9))
    {
      listcommands_noexit("-harmonicfilter",p,&s);
      printtostring(&s,"(-Killharm is accepted as a synonym for -harmonicfilter and is retained for backward compatibility; the output-column prefix follows the invoking token, so existing scripts that read Killharm_* columns continue to work unchanged.)\n\n");
      printtostring(&s,"Note that -harmonicfilter fits a Fourier series at one or more *known* periods and is distinct from -fourierfilter, which performs a full-band Fourier-domain high/low/band-pass/band-cut filter by DFT/FFT of the whole light curve.  Use -fourierfilter when you want spectral filtering without specifying periods in advance.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-fourierfilter"))
    {
      listcommands_noexit("-fourierfilter",p,&s);
      printtostring(&s,"Apply a Fourier-domain filter to the light curve.  A band filter (\"highpass\", \"lowpass\", \"bandpass\", \"bandcut\") and/or an analytic \"filterexpr\" is applied in frequency space, and the filtered light curve replaces the input (with one subtract-mode exception noted below).  The command uses GSL's mixed-radix complex FFT (O(N log N)) and requires a GSL-enabled build.\n\nThere are two algorithmic paths:\n\n\t1. Uniform sampling (or \"forcefft\"): mean-subtract, optional edge padding, complex FFT on the input samples, apply the band+taper+filterexpr mask to each bin (or 1-mask when subtracting), complex IFFT, add the mean back.  FFT bin spacing is df_fft = 1/(Ntot*delmin), with Ntot = Njd for padmode=wrap (the default) or Ntot = Njd + 2*floor(padfrac*Njd) for reflect/zero padding.\n\n\t2. \"resample <delta>\": linearly interpolate the light curve onto a uniform grid at spacing <delta>, run path 1 on that grid, then linearly interpolate the filtered result back to the original sample times.  Required for non-uniformly-sampled data.  Can be combined with \"gapbreak\" to split the light curve at large gaps and filter each segment independently.\n\nOn non-uniformly-sampled data *without* \"resample\" (and without \"forcefft\"), the command prints a warning to stderr and skips the filter for that light curve — the mag column passes through unchanged, subsequent LCs and subsequent pipeline commands are not affected, and the output columns for the skipped LC are set to Mean_Mag=0, RMS_Out=RMS_In, Nfreqcalc=Nfreqfilt=0.  The warning is silenceable with \"nowarn\".\n\nSubtract vs replace: in path 1, modes \"highpass\" and \"bandcut\" *without* \"filterexpr\" or \"fullspec\" compute the reject-band reconstruction and subtract it from the input (preserving the original pass-band content exactly, modulo FFT round-off).  All other path-1 cases and path 2 always replace the light curve with the pass-band reconstruction.\n\n");
      printtostring(&s,"The filter type is one of:\n\n\t\"full\"     — reconstruct the full Fourier series (use with \"filterexpr\" for an analytic filter).\n\t\"highpass\" — keep frequencies above minfreq.\n\t\"lowpass\"  — keep frequencies below maxfreq.\n\t\"bandpass\" — keep frequencies in [minfreq, maxfreq].\n\t\"bandcut\"  — remove frequencies in [minfreq, maxfreq].\n\nEach of minfreq / maxfreq may be specified as \"fix value\", \"list [column col]\", \"fixcolumn <name|num>\", \"expr expression\", or \"var <name>\", following the usual per-star parameter conventions.\n\n");
      printtostring(&s,"\"filterexpr expr [freqvar name]\" applies an analytic filter f(freq) on top of the selected band; the expression is evaluated at each trial frequency and the Fourier coefficients at that frequency are multiplied by the result.  By default the expression references the frequency as the variable \"f\" (e.g. \"filterexpr 'exp(-(f/0.5)^2)'\").  Use \"freqvar name\" to rename it if it collides with another variable in scope.  The filter expression may reference constants and per-star scalars, but not light-curve-vector variables.\n\n");
      printtostring(&s,"\"fullspec\" tells vartools to compute Fourier coefficients across the full Nyquist range even when the selected band is narrower.  Useful together with \"ofourier\" for writing the full coefficient file regardless of the filter.\n\n");
      printtostring(&s,"\"forcefft\" forces path 1 (direct FFT on the input samples) even when the detected sampling is not uniform.  On uniformly-sampled data the FFT path runs automatically, so \"forcefft\" is a no-op there; on non-uniform data \"forcefft\" prints a warning and runs the FFT anyway, treating the samples as evenly spaced (useful only when \"isuniform\" detection rejects a grid because of tiny numerical jitter — prefer \"resample\" for genuinely non-uniform sampling).\n\n");
      printtostring(&s,"\"taper <shape> deltafreq <value> [beta <value>]\" softens each band edge with a smooth transition.  Instead of a brick-wall cutoff at minfreq/maxfreq, the filter response goes from 0 to 1 (or 1 to 0) over the window [edge - deltafreq, edge + deltafreq] using the named shape.  This reduces Gibbs-style ringing in the reconstructed light curve at the cost of slightly widening the transition band.  <shape> is one of:\n\n\t\"linear\"   — linear ramp (sharpest transition, largest ringing).\n\t\"cosine\"   — raised cosine, 0.5*(1 - cos(pi*u)); aliases \"tukey\" and \"hann\".\n\t\"blackman\" — 0.42 - 0.5*cos(pi*u) + 0.08*cos(2pi*u); broader transition, lower sidelobes.\n\t\"kaiser\"   — Kaiser window with extra shape parameter \"beta <value>\" (beta ~= 5 gives a Hann-like taper; larger beta = smoother but wider transition).\n\nThe taper is applied to every cut edge of the current filter mode, so bandpass/bandcut pick up two transitions and highpass/lowpass pick up one.  With mode=\"full\" there are no edges so \"taper\" has no effect (a warning is printed).  If \"deltafreq\" is large enough that the two bandpass/bandcut tapers would overlap, the plateau is clipped to the midpoint and a warning is printed.  \"taper\" and \"filterexpr\" may be combined and compose multiplicatively.\n\n");
      printtostring(&s,"\"resample <delta>\" enables the non-uniform-sampling path: the LC is linearly interpolated onto a uniform grid at step <delta>, FFT-filtered on that grid, IFFT-reconstructed, and linearly interpolated back to the original sample times.  Required for non-uniformly-sampled data — there is no mathematically valid FFT on a non-uniform grid, so without resample the command skips that LC with a warning (see \"Non-uniform sampling without resample\" above).  <delta> accepts the keyword \"delmin\" (use the minimum dt of this LC, with a tiny-gap guard of 1e-12*T) or any of the standard per-star forms \"fix val\", \"var name\", or \"expr expression\".\n\n");
      printtostring(&s,"\"gapbreak <spec>\" (only valid after \"resample\") splits the LC at any inter-sample gap >= <spec> and filters each segment independently before concatenating.  For highpass and bandpass modes (where the DC bin is masked out) all segments are anchored at the overall-LC weighted mean so no inter-segment jumps appear.  If the largest gap exceeds 1/minfreq for a highpass/bandpass/bandcut mode, a warning is printed (the filter is asking about a frequency whose period is shorter than a data gap — inherently poorly defined, but the command still runs).  <spec> mirrors the -resample command's \"gaps\" clause: \"fix v\", \"expr e\", \"frac_min_sep v\" (v * min dt), \"frac_med_sep v\" (v * median dt), or \"percentile_sep v\" (v = percentile 0..100).\n\n");
      printtostring(&s,"\"ofourier outdir [nameformat fmt]\" writes the Fourier cos/sin coefficients to a file under outdir with suffix .fouriercoeffs (nameformat overrides the default filename pattern as for -o).\n\n");
      printtostring(&s,"\"padmode <mode> [padfrac <val>]\" controls how each segment is extended at its edges before the FFT.  The FFT implicitly treats the signal as periodic; when the first and last samples disagree (typical for astronomical light curves with trends) the wrap-around injects spurious spectral power and the filtered output shows Gibbs-style ringing near the start and end of each segment.  <mode> is one of:\n\n\t\"wrap\"     — no padding (current default, matches the FFT's native periodic extension).\n\t\"reflect\"  — mirror padfrac*N samples of the segment at each edge.  Usually the best choice: the mirror is continuous at the boundary so there's no implicit discontinuity.\n\t\"zero\"     — zero-extend each edge (around the segment mean).  Produces a smoother spectrum than \"wrap\" but introduces its own implicit step from the signal edge down to the mean.\n\npadfrac defaults to 0.5 for reflect/zero (doubling the total FFT length) and 0 for wrap.  For reflect the actual padding is clamped to N-1 samples per side.  The padded region is discarded after the IFFT, so the returned signal length matches the input.  padmode applies to both the direct-FFT (path 1) and the resample (path 2) paths.\n\n");
      printtostring(&s,"\"nowarn\" suppresses all per-LC runtime warnings from -fourierfilter: the non-uniform-sampling skip warning, the within-segment-gap-vs-minfreq advisory, the taper-edge-overlap warning, the forcefft-on-non-uniform warning, and the resample-delta-non-positive warning.  Useful in batch pipelines where the caller has vetted the data.  Parse-time warnings (kaiser beta without kaiser, taper with mode=full) are not suppressed since they flag user-facing CLI-usage issues.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-linfit")))
    {
      listcommands_noexit("-linfit",p,&s);
      printtostring(&s,"Fit a function that is linear in its free parameters to each light curve. \"function\" is the analytic function to fit (e.g. \'a*t^2+b*t+c\' for a quadratic function of time), paramlist is a comma-separated list of free parameters (e.g. 'a1,a2,a3' for the quadratic function). Note that the free parameters should have names that are not used by any vector variables (e.g. t, mag, err, or other variables defined by the -expr command or -inputlcformat option). Note that these variables may be used by other commands as well (e.g. on the right-hand-side of the -expr command). To store the best-fit model in a vector variable for use by later commands, give the \"modelvar\" keyword followed by the variable name. To redo the fit after rejecting outliers give the \"reject\" keyword followed by the sigma-clipping value to use for rejection. Use the \"useMAD\" keyword to measure the scatter about the fit with the MAD parameter rather than the default standard deviation. To iteratively reject outliers give the \"iter\" keyword. By default iterations will continue until no additional outliers are identified. To perform up to a fixed number of iterations give the \"fixednum\" keyword followed by the maximum number of iterations to allow. To subtract the best-fit model from the light curve give the \"correctlc\" keyword. To output the model to a file, give the \"omodel\" keyword followed by the directory. By default output files will have names of the form model_outdir/basefilename.linfit.model. Optionally give the \"format\" keyword and then a rule for specifying the name of the output model (see the \"nameformat\" option to the -o command). Use the \"fitmask\" keyword to restrict the points that are included in the fit. Points with maskvar > 0 will be used, while points with maskvar = 0 will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-LS",3) && strlen(c) == 3))
    {
      listcommands_noexit("-LS",p,&s);
      printtostring(&s,
"Perform a Generalized Lomb-Scargle (L-S) search of the light curves for periodic sinusoidal signals. The search is done over frequencies between fmin = 1/maxp to fmax = 1/minp, with a uniform frequency step-size of Delta f = subsample/T, where T is the time-span of the observations. For each of these three parameters, either give the value to use on the command-line (which will then be used for all light curves), give the \"var\" keyword followed by a variable that stores the value to use for a given light curve, or give the \"expr\" keyword followed by an analytic expression that will be evaluated to determine the value.\n\n");
      printtostring(&s,
"The program will find the Npeaks strongest peaks in the L-S periodogram. For each peak it will output the period found, log10(FAP) (the logarithm of the formal false alarm probability), and the spectroscopic signal to noise ratio (SNR) for the peaks (SNR = (LS - <LS>)/RMS(LS); where for the Generalized L-S we use the statistic LS=(chi_0^2 - chi(freq)^2)/chi_0^2 where chi_0^2 is chi^2 about the weighted mean and chi(freq)^2 is chi^2 about the best-fit sinusoidal signal with frequency freq; for the non-Generalized case, LS is the traditional normalized L-S statistic).\n\n");
      printtostring(&s,
"operiodogram is a flag that is either 1 to output the periodogram for each light curve to a separate file, or 0 not to. If it is set to 1, then the periodogram will be output to a file with the name $outdir/$basename\".ls\", where $basename is the base filename of the light curve. The output periodogram has the format: freq LS log10(FAP). Here LS is the same as described above. For the Generalized Lomb-Scargle periodogram it is restricted to lie between 0 and 1 (0 means no signal at all, 1 is a perfect sinusoidal variation), while for the traditional periodogram it is unbounded.\n\n");
      printtostring(&s,
		    "By default the Generalized Lomb-Scargle periodogram due to Zechmeister and K\\\"urster 2009, A&A, 496, 577 is calculated. This differs from the tranditional Lomb-Scargle periodogram in allowing for a floating mean and non-uniform errors. If you wish to compute the traditional periodogram give the \"noGLS\" keyword.\n\n");
      printtostring(&s,
"If the \"whiten\" keyword is given, then the light curve will be whitened at each peak period and the periodogram will be recomputed before searching for the next peak period. If \"whiten\" is used then the RMS used in finding the signal-to-noise ratio is computed on the whitened periodogram. The output spectrum will also contain the Npeaks successively whitened periodograms.\n\n");
      printtostring(&s,
"Use the \"clip\" keyword to change the clipping parameters for calculating the average and RMS of the power spectrum when computing the SNR value of a peak. clip is the sigma-clipping factor, and clipiter is a flag that is 1 or 0 to toggle iterative clipping. By default iterative 5-sigma clipping is used.\n\n");
      printtostring(&s,
"If the \"fixperiodSNR\" keyword is given, then log10(FAP) and the SNR will be given for a specific period as well as for the peaks. This period can either be from the most recent issued -aov or -aov_harm command (keyword \"aov\"), from the most recent -LS command (keyword \"ls\"), from the most recent -Injectharm command (keyword \"injectharm\"), it can be fixed to a particular value for all light curves (keyword \"fix\"), it can be specified as an additional column in the input list (keyword \"list\"; by default the next available column is assumed, use the \"column\" keyword to specify the column), or it can be set to an arbitrary previously computed statistic (using the \"fixcolumn\" option together with the name or number of the output column as seen with the -header or -numbercolumns options).\n\n");
      printtostring(&s,
		    "By default the formal false alarm probability is calculated using analytic expressions assuming Gaussian white noise and an empirical scaling for the number of independent frequencies searched. Give the keyword \"bootstrap\" to instead perform a bootstrap simulation to estimate the false alarm probability. The keyword should be followed by an integer giving the number of bootstrap simulations to perform. This simulated bootstrap light curves use the actual times of observation but take each flux/magnitude to be equal to an observed magnitude drawn at random (with replacement) from the light curve. Note that this procedure yields the false alarm probability assuming white noise, but not assuming Gaussian noise. The effect of sampling is also accounted for. When some of the simulations yield higher power peaks in their periodograms than the measured signal the reported false alarm probability will equal the fraction of simulations with higher power. In cases where none of the simulations have power exceeding the observed power the false alarm probability will be extrapolated based on a fit to the simulated distribution. As a result there may be a discontinuity in the relation between power and reported false alarm probability.\n\n");
      printtostring(&s,
"Optionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the periodogram. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      printtostring(&s,
"Cite Zechmeister and K\\\"urster 2009, A&A, 496, 577, and Press, W.H., Teukolsky, S.A., Vetterling, W.T. & Flannery, B.P. 1992, Numerical Recipes in C, 2nd ed. (New York: Cambridge University Press) if you use this tool (we use an appropriately modified version of the fasper algorithm from Numerical Recipes to calculate the periodogram). If you compute the traditional L-S periodogram rather than the default Generalized one, then the references are Lomb, N.R. 1976, A&SS, 39, 447, Scargle, J.D. 1982, ApJ, 263, 835, Press, W.H. & Rybicki, G.B. 1989, ApJ, 338, 277, and Press, W.H., Teukolsky, S.A., Vetterling, W.T. & Flannery, B.P. 1992, Numerical Recipes in C, 2nd ed. (New York: Cambridge University Press).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-magtoflux",10) && strlen(c) == 10))
    {
      listcommands_noexit("-magtoflux",p,&s);
      printtostring(&s,"Convert light curves from magnitudes into fluxes. This is the inverse of -fluxtomag. The conversion is flux = 10^((mag_constant - mag)/2.5) with the uncertainty propagated as sig_flux = flux * sig_mag / 1.0857. mag_constant is the magnitude of a source with a flux of 1 ADU. NaN and Inf magnitude values propagate through to the output flux and uncertainty.\n\nAlternatively, give the keyword \"normalize\" in place of mag_constant. In normalize mode, the fluxes are first computed using an arbitrary internal zero-point, and then both the flux array and the flux uncertainty array are divided by the median flux (NaNs are rejected from the median), so that the output light curve has a median flux of 1. The output is then independent of the choice of zero-point, which is why the mag_constant argument is not needed in this mode. This is useful when the absolute zero-point is unknown or unimportant -- e.g. when subsequent commands only care about relative variability.\n\nThis command does not yield any output to stdout.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-MandelAgolTransit",18) && strlen(c) == 18))
    {
      listcommands_noexit("-MandelAgolTransit",p,&s);
      printtostring(&s,"Fit a Mandel and Agol (2002) transit model to the light curve. The initial parameters either are automatically estimated using the results from bls if \"bls\" is specified, a blsfixper command, or they are entered directly in the command line as the values for P0, T00 etc. The parameters are P0 - period, T00 - time of transit, r0 - ratio of planet radius to star radius = Rp/R*, a0 - ratio of semi-major axis to star radius = a/R*, either \"i\" - the inclination angle in degrees, or \"b\" - the impact parameter, e0 - eccentricity, omega0 - argument of periastron in degrees, and mconst0 - the out of transit magnitude. If mconst0 is negative then it will be estimated directly from the light curve. \"quad\" or \"nonlin\" are used to specify the limb darkening law, either quadratic or non-linear, following Claret. The number of initial limb darkening coefficients must be 2 for quadratic limb-darkening or 4 for non-linear limb-darkening. fitephem fitr fita ... should be 1 or 0 depending on whether or not the corresponding parameter is allowed to vary. Here fitephem corresponds to varying P0 and T00. If fitRV is 1 then the program will simultaneously fit an RV curve stored in the file RVinputfile (first column JD, second column RV, third column RV error). The model RV will be output to the file RVmodeloutfile (this will be a model evaluated at a number of evenly spaced phase points rather than at the observed RV phases). If fitting RV specify the initial K0 and gamma0 together with flags fitK and fitgamma to specify whether or not these parameters are allowed to vary in the fit. Set correctlc to 1 to subtract the model from the light curve, set it to 0 to only perform the fit. omodel is a flag set to 1 or zero that can be used to output the model for the light curve, the output directory is then given in modeloutdir, the suffix \".mandelagoltransit.model\" will be appended to the filename. Use the \"modelvar\" keyword to save the best-fit model light curve to the variable var.  If the optional keyword \"ophcurve\" is given then a model phase curve will be output to a file in the directory outdir with suffix \".mandelagoltransit.phcurve\" with phases between phmin and phmax and a uniform step size of phstep. If the optional keyword \"ojdcurve\" is given then a model light curve will be output to a file in the directory outdir with suffix \".mandelagoltransit.jdcurve\" with times between the first and last times in the light curve and with a uniform step size of jdstep. Cite Mandel, K., & Agol, E. 2002, ApJ, 580, L171 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-matchedfilter",14) && strlen(c) == 14))
    {
      listcommands_noexit("-matchedfilter",p,&s);
      printtostring(&s,"Run an inverse-variance matched filter over the light curve to detect template-shaped transients or features (flares, transits, eclipses, bumps).  At each trial centre tau the algorithm fits a scaled, time-shifted template g(t - tau) plus a local constant offset c to the data within the support window:  y_i ~ a * g(t_i - tau) + c + noise_i,  with w_i = 1/sigma_i^2 (uniform weighting where sigma is missing).  The offset c is a nuisance parameter that absorbs the LC's local baseline, so the absolute magnitude of the LC does not have to be pre-subtracted; a_hat is the perturbation amplitude in light-curve units at the peak, not the absolute mean magnitude.  The best-fit amplitude and signed signal-to-noise are  a_hat(tau) = Cov_w(y, g) / Var_w(g)  and  SNR(tau) = a_hat(tau) * sqrt(sum_i w_i (g_i - <g>_w)^2),  taken over points with |t_i - tau| <= support_halfwidth.  The SNR is signed: positive for matches that share the template's orientation, negative for inverted matches (e.g. detecting a transit with a positive box template gives a strongly negative SNR).  The MF is scale-invariant in g, so the named templates are normalised to peak amplitude 1; SNR and a_hat then have the natural interpretation of \"amplitude over amplitude-uncertainty\" and \"amplitude in light-curve units at the peak\".\n\n");
      printtostring(&s,"The template-source mode is selected by the \"template\" keyword followed by one of the named-template variants.  All named templates have peak value 1 at the template's reference time; the amplitude scaling is handled internally by the inverse-variance MF formula.  With template-relative time s = t - tau:\n\n");
      printtostring(&s,"   exp        g(s) = exp(-s/tau)                          for s >= 0, else 0\n");
      printtostring(&s,"   doubleexp  g(s) = [(1-exp(-s/tau_rise)) * exp(-s/tau_decay)] / Apk  for s >= 0, else 0\n");
      printtostring(&s,"              (Apk normalises the rise-then-decay profile so the peak amplitude is 1)\n");
      printtostring(&s,"   flare      Davenport, Hawley, Hebb et al. 2014, ApJ, 797, 122 (eq. 1):\n");
      printtostring(&s,"              piecewise rise polynomial for -1 <= s/tfwhm <= 0,\n");
      printtostring(&s,"              two-component exponential decay for s/tfwhm > 0;\n");
      printtostring(&s,"              tfwhm is the rise FWHM.  A small (1 percent) discontinuity at s=0\n");
      printtostring(&s,"              is inherent in the published expression and is preserved as-is.\n");
      printtostring(&s,"   gauss      g(s) = exp(-s^2 / (2 sigma^2))\n");
      printtostring(&s,"   box        g(s) = 1 for |s| <= width/2, else 0\n");
      printtostring(&s,"   triangle   g(s) = 1 - 2|s|/width for |s| <= width/2, else 0 (symmetric V at s=0)\n");
      printtostring(&s,"   trap       Linear rise of duration 'rise', flat top of duration 'flat',\n");
      printtostring(&s,"              linear fall of duration 'fall'; centred in s = +/- (rise+flat+fall)/2.\n\n");
      printtostring(&s,"The \"file\" variant reads the template from a 2-column whitespace-separated ASCII file (column 1 = template-relative time s, column 2 = amplitude g(s)).  Lines starting with '#' and blank lines are skipped.  Rows are sorted by t and exact-duplicate t values are dropped at load time.  The template is evaluated by linear interpolation between adjacent loaded rows; g(s) is zero outside the file's t range (and also outside |s| > support_halfwidth, whichever is tighter).  The template need not be normalised -- the matched filter is scale-invariant in g and the reported amplitude is the perturbation amplitude in light-curve units, scaled to the file's peak value.\n\n");
      printtostring(&s,"The \"expr\" variant defines the template analytically.  The expression string is evaluated per data point with a stump variable bound to the template-relative time s = t_i - tau within the support window.  The stump variable is named 's' by default; pass an explicit 'varname NAME' before the expression to use a different name (e.g. when 's' collides with an existing variable in the LC scope).  The expression may reference the stump variable, per-star scalars, and constants; light-curve-vector variables (the LC's t, mag, err, or any other LCColumn / per-observation vector) are rejected at parse time because they would silently evaluate at observation 0 inside the matched-filter inner loop.  Example:  template expr \"exp(-s/0.005)*(s>0)\"  defines an exponential-decay flare template with tau = 0.005 d.  template expr varname x \"1 - 2*abs(x)/0.05\"  defines a triangle template with the time variable renamed to x.\n\n");
      printtostring(&s,"In all cases the support_halfwidth argument is an outer truncation window: g(s) is zero for |s| > support_halfwidth regardless of the template's intrinsic shape.  For templates with finite intrinsic support (box, triangle, trap, file), support_halfwidth should be at least half the intrinsic extent or the template will be clipped.  For decaying templates (exp, doubleexp, flare), support_halfwidth sets where the tail is truncated.\n\n");
      printtostring(&s,"Numeric scalars (template parameters, support_halfwidth, min_separation) follow the standard <\"var\" v | \"expr\" e | val> per-light-curve pattern: 'var' takes a previously-defined variable name and 'expr' takes a quoted analytic expression evaluated per light curve; otherwise a literal value is used for all light curves.\n\n");
      printtostring(&s,"The required \"mode\" keyword selects the algorithm.  Two modes are supported:\n\n");
      printtostring(&s,"   window -- exact for any time sampling; per-point sigma is used (heteroscedastic).  Trial centres are the light curve's own (sorted) time points and two cursors sweep forward through the data to identify each support window.  Per-LC cost is O(N * n_window) where n_window is the average number of data points falling within +/- support_halfwidth of each trial.\n\n");
      printtostring(&s,"   nfft   -- NFFT-batched evaluation (requires vartools built --with-nfft).  Each of the five per-tau sums needed by the matched filter is computed as one convolution via two adjoint NFFTs (for the two distinct point-weight arrays w_i and w_i*y_i) followed by five forward NFFTs against three pre-FFT'd kernels (the support indicator B, the template g, and g^2).  Per-LC cost is O(N_nfft * log(N_nfft) + N) where N_nfft is chosen so the kernel grid step is at most support_halfwidth/16.  The nfft path assumes HOMOSCEDASTIC sigma (a single median value is used for every point); if your light curve has wildly varying error bars, prefer mode window.  Sharp-edged templates (box, triangle, trap) also develop a few-percent spectral-leakage artefact near the support boundary in the nfft path -- not a problem for smooth templates (gauss, exp, doubleexp, flare).\n\n");
      printtostring(&s,"The required \"signs\" keyword sets the polarity filter applied to peak ranking and the noise estimate.  Use \"positive\" to look for bumps that match the template orientation (e.g. a Gaussian flare with a Gaussian template), \"negative\" for inverted matches (e.g. a transit with a positive box template), or \"both\" to rank by |SNR|.\n\n");
      printtostring(&s,"Npeaks distinct peaks are found by iteratively picking the most significant remaining trial (sign-filtered SNR) and masking a +/- min_separation window around its tau.  The default min_separation equals support_halfwidth (so neighbouring peaks must be separated by at least the template's own extent).  When the \"whiten\" keyword is given, the search additionally subtracts a_hat(tau_k) * g(t - tau_k) from a working copy of the light curve between peaks and recomputes SNR(tau) on the residuals before finding the next peak; the original light curve is restored on return so downstream commands see un-whitened data.  Output columns are MatchedFilter_Time_k_N, MatchedFilter_SNR_k_N (signed), and MatchedFilter_Amplitude_k_N per peak k=1..Npeaks; the signed SNR carries the polarity, so there is no separate sign column.  Per-light-curve MatchedFilter_Mean_SNR_N and MatchedFilter_RMS_SNR_N are computed over the sign-filtered trial grid and intended as a noise-floor estimate.\n\n");
      printtostring(&s,"Set omatchfile to 1 to write the trial-grid (t, SNR, amplitude) surface to outdir/$basename.mf (one row per trial; ASCII with a '# t SNR amplitude' header by default, switched to a compact binary format when -binaryperiodogram is set).  The \"maskpoints\" keyword takes the name of a per-LC variable and excludes points with maskvar <= 1e-7 from the periodogram (matching the -PDM / -aov maskpoints convention).\n\n");
      printtostring(&s,"Cite Davenport, J. R. A., Hawley, S. L., Hebb, L. et al. 2014, ApJ, 797, 122 (ADS bibcode 2014ApJ...797..122D) when using the 'flare' template.  The matched-filter formulation itself is standard; Turin, G. L. 1960, IRE Transactions on Information Theory, IT-6, 311 (\"An introduction to matched filters\") is a canonical reference.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-match")))
    {
      listcommands_noexit("-match",p,&s);
      printtostring(&s,"Perform a row-by-row match of a datafile to the light curve, adding columns from the datafile into the set of light curve columns. Either a single file to match every light curve should be specified by using the \"file\" keyword, or a separate file to use for each light curve should be read-in from the input light curve list file using the \"inlist\" keyword and then giving the column number in the list to read these files from. Note that any file that ends in a \".fits\" extension will be assumed to be a binary FITS table. The optional \"opencommand\" keyword can be given to apply a shell command to each match file before reading it in. In this case 'command' is a string which is passed to the shell with instances of %s replaced by the filename as read in from the input list, and instances of %% replaced by %. The command will be executed by the shell (after substituting %s and %%) and the match file will be read from the stdout of that command. The optional keywords \"skipnum\" and \"skipchar\" can be used to specify a number of lines to skip at the start of each match file, and to change the comment character(s). Lines for which the first non-white-space character matches one of the comment characters will be skipped (the default is \"#\"). Multiple comment characters can be specified using a comma-separated list. Use the \"delimiter\" option to specify a character or string to use for delimiting between columns. The default is white space.\n\nAfter indicating how the match file(s) is(are) to be read in, next use the \"matchcolumn\" keyword to indicate which column in the match file to match the light curve to, and which variable in the light curve to match on. Note that for any entries in the match column of the match file that are not unique, only one of the rows will be matched to the light curve. If there are non-unique entries in the match column of the light curve, each row will be matched to the same row from the match file. To specify the light curve variable to match on use the varname:colnum format, where varname is the variable name in the light curve to match on, and colnum is the column number from the match file to use for matching. If the input match file is a FITS binary table, then you can give the column header name instead of the column number. If only colnum is specified, then the time variable will be used for matching, or the ID variable if the \"-matchstringid\" option was given to vartools.\n\nNext give the \"addcolumns\" keyword, and indicate the additional columns in the light curve to read in from the match file and merge into the light curve. For each column give the variable name and the column number (or optionally the column header name for a FITS binary table). You may also optionally give the datatype for the column and a scanf format string for reading in the data from the file. Both of these follow the same syntax as in the \"-inputlcformat\" option. Any variable that has not yet been defined will be added into the light curve through the matching, while for any variable that already exists the existing data in that column will be replaced with the data from the match file.\n\nLastly indicate the method for handling rows in the light curve that do not match to the match file. If the \"cullmissing\" keyword is given, then the non-matching row will be removed from the light curve. If the \"nanmissing\" keyword is given, then any double or float columns added to the light curve will be set to NaN, any int, long, short or char columns added will be set to 0, and any string columns will be set to \"NaN\". If the \"missingval\" keyword is used, then the missing rows of the added columns will all be set to value (cast into the appropriate data type).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-medianfilter",13) && strlen(c) == 13))
    {
      listcommands_noexit("-medianfilter",p,&s);
      printtostring(&s,"Apply either a high-pass or a low-pass median filter to the light curve. By default, a high-pass filter is applied, i.e. the median magnitude of all points within 'time' of a given observation is subtracted from that observation. If \"average\" or \"weightedaverage\" is specified then it will be the average magnitude or the weighted average magnitude that is subtracted. If the \"replace\" keyword is given, then each point in the light curve will be replaced with the running median (or the average or the weighted average). In this case the command acts as a low-pass filter.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-microlens",10) && strlen(c) == 10))
    {
      listcommands_noexit("-microlens",p,&s);
      printtostring(&s,
	      "Fit a simple microlensing model to the light curve. This program uses the functional form for the model given by Wozniak, P. R., et al. 2001, AcA, 51, 175. For each parameter you can optionally specify the source for the initial parameter value: either \"fix\" the initial value for all light curves to the value fixval, use \"list\" to specify the value as an additional column in the input list (by default it will be the next available column, use the \"column\" keyword to specify the column), use \"fixcolumn\" to take the initial value from a previously computed statistic, or use \"auto\" to automatically determine the initial parameter value. The default for each parameter is \"auto\". You can then optionally specify an initial step size for each parameter for use in the downhill simplex fit. You may also optionally use \"novary\" to not vary this parameter in the fit. Use the \"correctlc\" keyword to subtract the model fit from the light curve before passing to the next command, and the \"omodel\" keyword to output the model. The suffix will be \"microlens\".\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strcmp(c,"-nonlinfit")))
    {
      listcommands_noexit("-nonlinfit",p,&s);
      printtostring(&s,"Fit a function that is nonlinear in its free parameters to each light curve. \"function\" is the analytic function to fit (e.g. 'a*exp(-(t-t0)^2/2/sigma^2)+b' for a Gaussian function in time).\n\n");
      printtostring(&s,"\"paramlist\" is a comma-separated list of parameters to vary. For each parameter you must specify the initial guess and step-size using the format var=init:step. For example, if the initial value for t0 is 5.0, and its step-size is 2.0, and if the initial value for sigma is 10.0 and its step-size is 8.0 you would give the expression 't0=5.0:2.0,sigma=10.0:8.0'. You may also use more complicated analytic expressions involving statistics computed by prior VARTOOLS commands to initialize the variables. Note that the free parameters should have names that are not used by any vector variables (e.g. t, mag, err, or other variables defined by the -expr command or -inputlcformat option). Note that these variables may be used by other commands as well (e.g. on the right-hand-side of the -expr command).\n\n");
      printtostring(&s,"If there are any parameters in the function which enter linearly, you may optimize these using linear least squares by giving the keyword \"linear\" and then providing the list of parameters. For example, this could be 'linear a,b' in the Gaussian case. Doing this speeds up the optimization for these parameters, however they will be excluded from the posterior distribution used to calculate uncertainties or other statistics if using the mcmc fitting method.\n\n");
      printtostring(&s,"You may use an analytic expression for the magnitude uncertainties used in calculating the likelihood function by giving the keyword \"errors\" followed by the expression. Parameters which are varied in the fit may be included in this expression.\n\n");
      printtostring(&s,"By default this command assumes uncorrelated errors. You may optionally allow for correlated uncertainties by using the \"covariance\" keyword. This command support three different noise models: a squared exponential model where the covariance between times t_i and t_j is proportional to amp_var*exp(-(t_i-t_j)^2/(2*rho_var)^2), an exponential model where the covariance is proportional to amp_var*exp(-|t_i-t_j|/rho_var), and a so-called Matern model where the covariance is given by amp_var*C(nu_var,x)*K_nu(x) with x=sqrt(2*nu_var)*(|t_i-t_j|)/rho_var and C(x,y)=(2^(1-x)/Gamma(x))*(y)^x with K_nu being the modified Bessel function of the second kind, and Gamma the usual gamma function. In this case nu_var>0, rho_var>0 and amp_var>0 are the three parameters characterizing the model, with rho_var being the correlation length scale, amp_var being the amplitude, and nu_var characterizing the shape of the correlation tale (when nu_var=0.5 the correlation is exponential in |t_i-t_j| whereas when nu_var -> infinity it converges to the squared exponential model). To use the squared exponential model or the exponential model provide the \"squareexp\" keyword, or the \"exp\" keyword, following \"covariance\" and then provide the names of the variables that will be used for amp_var and rho_var, respectively. For the Matern model provide the \"matern\" keyword and the names of the variables to be used for amp_var, rho_var, and nu_var. If these variables do not appear in the parameter list, then they should be specified as 'amp_var=expr' where amp_var is the name of the variable to use, and expr is an expression used to determine the fixed value to be used for this parameter. If they are provided in the free parameter list, then just the name of the variable should be given here. The covariance parameters will be forced by the program to be positive and non-zero. Note that linear fitting of a subset of the parameters is not permitted when the covariance option is used.\n\n");
      printtostring(&s,"You may place priors on the variables using the keyword 'priors' and then providing a comma-separated list. Each entry in the list should evaluate to -2*ln(P) where P is the prior probability for a variable given its value. For example, to place a Gaussian prior on t0 with mean 4.0 and standard deviation 3.0 you would use 'prior (t0-4.0)^2/3.0^2'.\n\n");
      printtostring(&s,"To place constraints on the parameters use the keyword 'constraints' and provide a comma-separated list. For example, to require sigma > 0, use 'constraints sigma>0'.\n\n");
      printtostring(&s,"You must specify a method for fitting the function. The allowed values are 'amoeba' to run a down-hill simplex optimization, or 'mcmc' to run a Differential Evolution Markov Chain Monte Carlo routine.\n\n");
      printtostring(&s,"If you use amoeba, you may also optionally specify the convergence tolerance which is minimum fractional change in chi^2 between iterations, or maxsteps which is a maximum number of iterations to try before giving up. A column will be included in the output ascii table indicating whether or not the fit converged.\n\n");
      printtostring(&s,"If you use mcmc, then you may also optionally specify the number of accepted links to run in a given fit ('Naccept') or the total number of links to run ('Nlinkstotal'). By default the Nlinkstotal option is assumed with a value of 100000. You may also specify an initial fraction of the chain to ignored in computing statistics from the posterior distribution ('fracburnin'; the default is 0.1). The optional 'eps' parameter controls the scale of random variations allowed in generating proposed parameter sets using the differential evolution model (the default is 0.001). By default the downhill simplex algorithm is run initially before beginning the mcmc procedure, this can be skipped by giving the \"skipamoeba\" keyword. By default the median and standard deviation for each of the parameters varied in the mcmc will be included in the output ascii table. You may change the statistics, and or the quantities that are used with the 'chainstats' keyword. You must then provide a comma-separated list of analytic expressions to calculate from the chain, and a comma-separated list of statistics to report for each of the expressions. The available statistics are the same as for the '-stats' command. You may set a maximum limit to the total amount of memory to be used by this mcmc run with the 'maxmemstore' keyword followed by the limit in GB. This will limit the length of the chain used for calculating the statistics. The default is 4.0.  If you wish to output the chains themselves, provide the 'outchains' keyword followed by the directory to output the chains to. Each chain will be written to a file of the form outdir/lcname.mcmc, where lcname is the basename of the input light curve file. You can optionally modify the naming convention using the \"format\" keyword (see the \"nameformat\" option to the -o command for syntax). The chain file will have one column per quantity calculated (by default these are just the varied parameters) followed by -2*ln(L) where L is the likelihood for that link. You can reduce the number of links output to the chain file using the 'printevery' keyword.\n\n");
      printtostring(&s,"To store the best-fit model in a vector variable for use by later commands, give the \"modelvar\" keyword followed by the variable name. To subtract the best-fit model from the light curve give the \"correctlc\" keyword. To output the model to a file, give the \"omodel\" keyword followed by the directory. Output files will have names of the form model_outdir/basefilename.nonlinfit.model. Optionally give the \"format\" keyword and then a rule for specifying the name of the output model (see the \"nameformat\" option to the -o command).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-o",2) && strlen(c) == 2))
    {
      listcommands_noexit("-o",p,&s);

      printtostring(&s,"Output the light curves to directory outdir or to the file outname. If a light curve list is used, the directory form will be used, if a single light curve is read in, then the outname form will be used.\n\nThe default output filename for the outdir form is: $outdir/$inname where inname is the base filename of the input light curve.\n\nYou can optionally specify a format rule for the output name by giving the \"nameformat\" keyword followed by the formatstring. In that case the output filename will be $outdir/$formatstring with instances of %s replaced with $inname, instances of %b replaced with $inname stripped of any final extension, instances of %d replaced with the light curve number (starting with 1), instances of %0nd where n is an integer replaced with the formatted light curve number, and instances of %% will be replaced with %. For example, if the second line in the file \"inlist\" is \"tmp/2.lc\", the command \"vartools -l inlist -rms -o ./directory nameformat file%s%05d.txt\" would result in copying the file \"tmp/2.lc\" to \"./directory/file2.lc00002.txt\". As another example, if the first line in the file \"inlist\" is \"tmp/2.tmp.lc\", the command \"vartools -l inlist -rms -o ./directory nameformat %b.txt\" would result in copying the file \"tmp/2.tmp.lc\" to \"./directory/2.tmp.txt\".\n\nAlternatively you can use the \"namecommand\" keyword to execute a shell command (e.g., sed or awk) to determine the name of the output light curve. Here the command 'echo $fulllcname $outdir $lcnum' will be piped into the command given by the user after the \"namecommand\" keyword, and the name of the light curve will be set to the output of the resulting process. Here $fulllcname is the full name of the input light curve file as read in from the input list, outdir is the output directory specified for this -o command, and lcnum is the light curve number. In the prior example where the second line the file \"inlist\" is \"tmp/2.lc\", the command \"vartools -l inlist -rms -o ./directory namecommand 'gawk '\"'\"'{n = split($1,s1,\"/\"); split(s1[n],s2,\".\"); print $2\"/\"s2[1]\".\"$3\".txt\";}'\"'\"''\" would copy the file \"tmp/2.lc\" to \"./directory/2.2.txt\".\n\nThe \"namefromlist\" option can be used to indicate that each output filename should be read from the input light curve list file. The outdir will be prepended to each filename. By default this will be taken from the next unused column in the list. Give the \"column\" keyword, followed by the column number, to specify the column to use.\n\nThe \"changesuffix\" option takes two arguments oldsuffix and newsuffix; after the default output basename has been constructed, any trailing oldsuffix on that basename is stripped (if present) and newsuffix is appended.  For example, with \"changesuffix .fits .txt\" an input light curve foo.fits would be written as foo.txt; with \"changesuffix '' .lc\" the trailing oldsuffix step is skipped and .lc is simply appended; with \"changesuffix .fits ''\" the trailing .fits is stripped with nothing appended.  Use this when the default output names are misleading (e.g. when ASCII output is being written for FITS-named inputs).  \"changesuffix\" is mutually exclusive with \"nameformat\", \"namecommand\", and \"namefromlist\".  It is applied before any \"fits\", \"gzip\", or \"bzip2\" suffixes are added.\n\nIf a single light curve is read in, then the parameter given to -o is the name of the output light curve. The \"nameformat\" option and formatstring, \"namecommand\" option and command, or the \"namefromlist\" option will be ignored if they are given. If \"-\" is given for outname, then the light curve will be output to stdout. In that case you should also use the -quiet command to avoid mixing the output light curve with the output statistics.\n\nBy default the output light curves will have three columns: time, mag, and err. You can use the \"columnformat\" keyword to change this format. The formatstring is a comma-separated list of variable names to output, optionally using a colon after each variable name to specify the printf format to use for that variable. For example, \"columnformat t:%.17g,mag:%.5f,err:%.5f,xpos:%.3f\" would output the variables t, mag, err, and xpos using formats %.17g, %.5f, %.5f, and %.3f respectively. Here xpos is a non-default variable that one would have read-in with the -inputlcformat command. If the light curves are output in fits format, then terms after the colon will be used to specify the units of the column in the light curve header. Additionally a colon can optionally be used after the units, and the text after that colon will be included in the fits header COMMENT under the ASTROPY-SERIALIZED-COLUMNS section as an additional description of the column. An additional optional colon after the description can be used to specify an alternative \"units\" value for the column to add in the fits header COMMENT under the ASTROPY-SERIALIZED-COLUMNS section.\n\nAs an alternative to \"columnformat\", the \"allcols\" keyword emits every light-curve-vector variable that has been defined by commands appearing before this -o in the command sequence, each under its own variable name as the column label. A default printf format is chosen per datatype: %.17g for double-precision, %.9g for single-precision floats, %d for integer types, %s for strings, and %c for characters. This covers the standard t/mag/err columns, any auxiliary columns read via -inputlcformat, and any new LC vectors created by earlier commands in the pipeline (for example the \"phasevar\" variable produced by -Phase, or a model variable stored via -linfit or -nonlinfit \"modelvar\"). When writing an ASCII output light curve, \"allcols\" also prepends a header line of the form \"# name1 name2 ...\" listing the column names so downstream readers (including pyvartools) can recover them automatically. \"allcols\" and \"columnformat\" cannot be combined; use \"columnformat\" when you need per-column format control.\n\nBy default a single space character is used to delimit columns when outputing ascii data. You can change the character used for delimiting columns by giving the keyword \"delimiter\" followed by the character to use.\n\nBy default light curves are output in ascii format. Give the keyword \"fits\" to output the light curves in binary fits table format. The output light curve will have the extension \".fits\" appended if it is not already present. Give the keyword \"copyheader\" to copy the primary header from the input light curve (if it was a fits format light curve) to the output fits light curve. Give the keyword \"logcommandline\" to log the vartools command line to the file header. The keyword \"noclobber\" may be used to prevent overwritting any existing files. VARTOOLS will terminate if it encounters an existing file with noclobber set.\n\nGive the keyword \"gzip\" or \"bzip2\" to compress the output. The corresponding extension (.gz or .bz2) is appended to the output filename if not already present, and the data are piped through the \"gzip\" or \"bzip2\" external program (which must be on PATH). Combined with \"fits\", \"gzip\" produces a compressed FITS file via cfitsio's native .fits.gz support; combining \"fits\" with \"bzip2\" is not supported. Compression keywords cannot be combined with \"-\" (stdout) when \"fits\" is also given.\n\nGive the \"forceoutdirmode\" keyword to treat the -o argument as an output directory even when the input was supplied via -i (single-file mode), with the per-LC basename derived from the input light curve's name. This is useful in conjunction with the in-process libvartoolspipeline driver, where each call processes a single light curve but the caller wants a directory of named output files (one per call). It is a no-op under -l, where the directory interpretation is the default.\n\nGive the \"capture\" keyword to skip writing a file and instead snapshot the current light-curve state into an in-memory buffer keyed by the -o argument (which is interpreted as an opaque id, not a path). Used by the libvartoolspipeline driver to satisfy cmd.o(capture=True) without disk I/O. Each \"capture\" id must be unique across the pipeline; vartools errors out at parse time if two -o capture commands share an id. Multiple \"capture\" -o commands at different points in the chain produce distinct snapshots, so the caller can read back the LC state at each captured point. From the CLI this keyword is mostly useful for libvartoolspipeline embedders; the standalone vartools binary has no public API to read the captured buffers back, so a non-library CLI invocation effectively discards the snapshot.\n\nGive the \"capture_id\" keyword followed by an id to write the file as normal *and* also snapshot the post-write LC state into the in-memory buffer keyed by the given id.  This is the combined form: vartools fopen/fwrite the file at the path given by the -o argument, then memcpy the current LC variables into the captured-LC slot.  Mutually exclusive with \"capture\" (which has no path-write).  Useful when a library driver wants both a persistent file artifact on disk and the post-write arrays in Python without having to re-read the file.\n\n");
      commandfound = 1;
    }
  if(all == 1 || ((!strncmp(c,"-Phase",6) || !strncmp(c,"-phase",6)) && strlen(c) == 6))
    {
      listcommands_noexit("-Phase",p,&s);
      printtostring(&s,"Replace the time variable of a light curve with its phase and sort the light curve by the phase. The period for phasing is either taken from the last aov command, the last ls command, the last BLS command, is set to an arbitrary previously computed statistic by giving the name or number of the output column as seen with the -header or -numbercolumns options (the \"fixcolumn\" option), is specified in the list (in this case the list must be used), or is fixed to the value P specified on the command line. The user may optionally specify a reference time for phase = 0 (T0) by giving \"T0\" followed either by \"bls\" and the phase to assign the time of mid-transit found from the last bls command, by \"fixcolumn\" and the name or number of a previously computed statistic, by \"list\" (in which case the value to use for each light curve is given in the input list), or by \"fix\" and the T0 value to use for all processed light curves. By default t0 is the initial time in the light curve. If the \"phasevar\" keyword is used, then the phases will be stored in the variable var, rather than overwriting the times. The optional \"startphase\" keyword may be used to change the range of phases (by default they run from 0 to 1, using this keyword will cause them to run from startphase to startphase+1).\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-print"))
    {
      listcommands_noexit("-print",p,&s);
      printtostring(&s,"Print the value of a variable to the output table. Provide a comma-delimited list of previously defined variables to print. Note that this command will output one value per light curve, so if the variable is a light curve column-type variable (i.e., it is a vector of length equal to that of the light curve) only the value at the initial time will be output in the table.\n\nBy default the output table will have column names of the form Print_${varname}_${varnum}_${commandnum} where ${varname} is the name of the variable, ${varnum} is the number of the variable (starting from zero) in the list of variables that is provided to the -print command, and ${commandnum} is the usual command number appended to the end of every column name. Use the \"columnnames\" option, followed by a comma-delimited list of strings to change the column name in the output table for each variable. The term \"_${commandnum}\" will still be appended to the end of the name, unless the -columnsuffix option is used before calling this command.\n\nUse the \"format\" option, followed by a list of printf-style format codes, to specify the format of the output value in the table.\n\n");
      commandfound = 1;
    }
#ifdef _HAVE_PYTHON
  if(all == 1 || !strcmp(c,"-python"))
    {
      listcommands_noexit("-python",p,&s);
      printtostring(&s,"Run arbitrary python routines on a light curve. Either provide a string on the command line with python code to apply to the light curve, or give the \"fromfile\" keyword followed by the name of a file with python code to run. VARTOOLS will take the commands supplied by the user and embed them within a python function which receives variables from VARTOOLS, executes the code supplied by the user, and then returns the variables back to VARTOOLS. VARTOOLS will use the python C library to compile this function and then execute it on each light curve to be processed. Note that in order to access the variable data VARTOOLS will automatically \"import numpy\", so you may use routines within this module without importing it explicitly.\n\nAny code that you would like to execute through python before running the processing function on each light curve (e.g., code that defines your own functions that are then called through the commandstring) can be supplied by providing the \"init\" keyword and then either giving the code as a single string on the command line, or giving the \"file\" keyword followed by the name of a file from which the code will be imported.\n\nBy default VARTOOLS will run every -python command as a separate sub-process, meaning, for example, that any changes that you make to global variables in one -python command will not be seen by other -python commands. Similarly each command will only use its own initialization code. You can optionally combine multiple calls to -python on the VARTOOLS command-line into a single sub-process by using the \"continueprocess\" keyword. Supply the keyword and then the number of the prior -python command whose sub-process a new -python command should use. The first call to \"-python\" on the command line will have prior_python_command_nnumber=1, the second will have prior_python_command_number=2 and so on. If you use the \"continueprocess\" keyword then you will not supply any initialization code for this command. The command will instead inherit the initialization code that was executed for the prior -python command.\n\nBy default all active variables will be passed from VARTOOLS into the python function and will then be returned to VARTOOLS. The input variables are provided as numpy arrays, except in the case of variables storing string data which are supplied as lists. To specify the variables which are input and output from the command you can use the \"vars\" keyword followed by a comma-separated list of variable names, or you can use the \"invars\" and/or \"outvars\" keywords to separately specify the variables that are input and output. If you would like any variables to be output to the ASCII table (e.g., statistics that you compute from the light curves) use the \"outputcolumns\" keyword followed by a comma-separated list of variable names. Note that light curve vectors or variables storing string data cannot be included in this list.\n\nBy default VARTOOLS will only send one light curve at a time to the user function. If, however, you wish to pass all of the light curves to PYTHON at once, you can supply the \"process_all_lcs\" keyword. In that case light curve vectors will be supplied as a list of numpy arrays, while other variables, such as those storing values computed for each light curve by a command, will be provided as numpy arrays.\n\nNote that if VARTOOLS is run with the -parallel option, then a separate python sub-process will be run for each thread. This allows for parallel processing of the light curves through python without using the python global interpreter lock. Note that because we are using separate processes, the initialization code will be executed separately for each thread, meaning extra over-head for each thread used, and any changes that you make to global variables in one thread will not be visible to other threads.\n\nBy default VARTOOLS will terminate if the python command returns in error for any light curve. Use the \"skipfail\" keyword to instead skip only subsequent processing of the light curve that produced the error, but continue processing of additional light curves in the input list. Note that if all light curves are being processed, then VARTOOLS will still terminate on any error.\n\nSee \"vartools -example -python\" for examples of how to use this command.\n\n");
      commandfound = 1;
    }
#endif
#ifdef _HAVE_R
  if(all == 1 || !strcmp(c,"-R"))
    {
      listcommands_noexit("-R",p,&s);
      printtostring(&s,"Run arbitrary R routines on a light curve. Either provide a string on the command line with R code to apply to the light curve, or give the \"fromfile\" keyword followed by the name of a file with R code to run. VARTOOLS will take the commands supplied by the user and embed them within an R function which receives variables from VARTOOLS, executes the code supplied by the user, and then returns the variables back to VARTOOLS. VARTOOLS will execute this function on each light curve to be processed.\n\nAny code that you would like to execute through R before running the processing function on each light curve (e.g., libraries that you wish to load, or code that defines your own functions that are then called through the commandstring) can be supplied by providing the \"init\" keyword and then either giving the code as a single string on the command line, or giving the \"file\" keyword followed by the name of a file from which the code will be imported.\n\nBy default VARTOOLS will run every -R command as a separate sub-process, meaning, for example, that any changes that you make to global variables in one -R command will not be seen by other -R commands. Similarly each command will only use its own initialization code. You can optionally combine multiple calls to -R on the VARTOOLS command-line into a single sub-process by using the \"continueprocess\" keyword. Supply the keyword and then the number of the prior -R command whose sub-process a new -R command should use. The first call to \"-R\" on the command line will have prior_R_command_nnumber=1, the second will have prior_R_command_number=2 and so on. If you use the \"continueprocess\" keyword then you will not supply any initialization code for this command. The command will instead inherit the initialization code that was executed for the prior -R command.\n\nBy default all active variables will be passed from VARTOOLS into the R function and will then be returned to VARTOOLS. The input variables are provided as vectors. To specify the variables which are input and output from the command you can use the \"vars\" keyword followed by a comma-separated list of variable names, or you can use the \"invars\" and/or \"outvars\" keywords to separately specify the variables that are input and output. If you would like any variables to be output to the ASCII table (e.g., statistics that you compute from the light curves) use the \"outputcolumns\" keyword followed by a comma-separated list of variable names. Note that light curve vectors or variables storing string data cannot be included in this list.\n\nBy default VARTOOLS will only send one light curve at a time to the user function. If, however, you wish to pass all of the light curves to R at once, you can supply the \"process_all_lcs\" keyword. In that case light curve vectors will be supplied as lists of vectors, while other variables, such as those storing values computed for each light curve by a command, will be provided as lists.\n\nNote that if VARTOOLS is run with the -parallel option, then a separate R sub-process will be run for each thread. Note that because we are using separate processes, the initialization code will be executed separately for each thread, meaning extra over-head for each thread used, and any changes that you make to global variables in one thread will not be visible to other threads.\n\nTo run this command you need to have set the R_HOME environment variable. If R is in your PATH you can find the appropriate value for it by running \"R RHOME\" from the command-line. You may also wish to add the line \"export R_HOME=$(R RHOME)\" to your .bashrc file, or the equivalent version to a file called at start-up for your shell.\n\nBy default R will run as quietly as possible, as if it is called from the command line with the --slave option is passed to it. To get more information output to stdout use the \"verbose\" option. Note that this messages may interfere with interpretting the results from the vartools output statistics table that is by default sent to stdout as well.\n\nSee \"vartools -example -R\" for examples of how to use this command.\n\n");
      commandfound = 1;
    }
#endif
  if(all == 1 || !strcmp(c,"-resample"))
    {
      listcommands_noexit("-resample",p,&s);
      printtostring(&s,"Resample the light curve onto a new time-base. All light curve vectors will be resampled. First specify the method for resampling. Options include \"nearest\" to set resampled values to the value of the observation that is closed in time, \"linear\" to do linear interpolation between points, \"spline\" to do cubic spline interpolation, \"spline_monotonic\" to do cubic spline interpolation with the interpolating function constrained to be monotonic between input observations, or \"bspline\" to interpolate with a Basis-spline function. For \"spline\" interpolation you may optionally specify the left and right boundary conditions for the spline. For \"bspline\" interpolation you may optionally specify the number of breaks (the default is 15) and the order of the spline function (the default is 3). If the number of breaks is < 2, then the routine will increase the breaks until chi squared per degree of freedom is less than one. Caution, this can be quite slow. Light curve vectors containing text data rather than numeric data (e.g., image ids) will be resampled using the \"nearest\" method irrespective of what method is specified for the numeric data.\n\n");
      printtostring(&s,"By default the code will resample the light curve onto a uniform time base running from the first observed time in the light curve to the last time, using a time step equal to the minimum time separation between consecutive points in the input light curve. You may change the start time, the stop time, the time separation (or, instead, the number of points in the resampled light curve) using the \"tstart\", \"tstop\", and \"delt\" or \"Npoints\" keywords. For each quantity you may either \"fix\" it to a specified value for all light curves, you may have it set to a column output from the a previous command (\"fixcolumn\"), you may read the value from the input light curve \"list\", or you can provide an analytic \"expr\"ession which is evaluated to determine the value of the quantity for each light curve. If you wish to use a general time-base (not necessarily uniform) give the \"file\" keyword and the indicate a file to read the new times from. This may either be a \"fix\"ed file that is used for all light curve (use the \"column\" keyword after the file name to give the column in the file containing the times to use, by default the first column is assumed), or you can use a different file for each light curve with the name of the file read-in from the input light curve \"list\". If you read the filenames from the light curve list, by default the next unused column in the list will be assumed. Use the \"listcolumn\" keyword to change which column in the list gives the names of the files. You can also change the column from which the times are read within these files using the \"tcolumn\" keyword.\n\n");
      printtostring(&s,"By default the same resampling method will be used for all points in the light curve. By giving the \"gaps\" keyword you can make the method depend on how far away a resampled time is from the closest observed time. You first need to indicate how the time separation used to distinguish between the near and far points will be determined. The \"fix\" keyword sets it to a particular value given on the command line. The \"fixcolumn\" keyword sets it to the result of a previously executed command. The \"list\" keyword will cause the values to be tken from the input light curve list file (use the \"column\" keyword to specify the column, otherwise the next available column will be assumed). Use the \"expr\" keyword to provide an analytic expression to be evaluated for each light curve. Use the \"frac_min_sep\" keyword to set the time separation to a fixed factor times the minimum separation between subsequent points in the input light curve (e.g. if you give \"frac_min_sep 5.0\" and the minimum separation between points in the light curve is 1 day, then the separation timescale will be set to 5 days). Use the \"frac_med_sep\" keyword to set the time separation to a fixed factor times the median separation between subsequent points in the input light curve. Or use the \"percentile_sep\" keyword to use a percentile of the input separations (e.g., if you give \"percentile_sep 70\", then the N separations in the input light curve will be ordered, and the separation to be used for distinguishing between near and far points will be set equal to the 0.7*N longest separation in the input light curve.).  After specifying how the separation is to be determined, you must next indicate the resampling method to be used for the far resampled points. The method specified before the \"gaps\" keyword will then apply to the near resampled points. The resampling options here are the same as discussed above.\n\n");
      printtostring(&s,"You may also use a different method for resampled points which are extrapolations rather than interpolations. Give the \"extrap\" keyword, followed by the method to use (options are as already discussed).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-percentileratios",17) && strlen(c) == 17))
    {
      listcommands_noexit("-percentileratios",p,&s);
      printtostring(&s,"Compute robust scatter statistics from the magnitude distribution of each light curve.  For each pair of percentiles (p, q) with 0 < p < q < 100, two statistics are emitted:\n\n  amp_p_q  = pct(q) - pct(p)\n  asym_p_q = (pct(q) - median) / (median - pct(p))\n\nplus one additional statistic that does not depend on the pair list:\n\n  medmeddev_over_stddev = median(|x - median(x)|) / stddev(x)\n\nFor any symmetric distribution the asym statistics tend to 1.0; positively-skewed distributions (heavy upper tail) produce asym > 1 and negatively-skewed distributions produce asym < 1.  For independent Gaussian noise medmeddev/stddev tends to 0.6745 in the large-N limit, with smaller values indicating heavier tails and larger values indicating lighter tails or significant outliers.\n\nThe default pairs are (5, 95) and (1, 99).  Use the optional \"percentilepairs\" keyword followed by a comma-separated list p1:q1,p2:q2,... to override the defaults.  Each pair must satisfy 0 < p, q < 100 and p != q; pairs with p > q are silently adjusted to p < q; duplicate pairs are rejected at parse time.  Floating-point percentiles are accepted (e.g. percentilepairs 2.5:97.5).\n\nPercentile values are computed using the same interpolation convention as the -stats command, so PERCENTILERATIOS values are directly comparable to the corresponding pct(p) columns from -stats.  NaN magnitudes are dropped before any statistic is computed; light curves with fewer than two finite magnitudes, and ratios with a zero denominator (e.g. median == pct(p), or stddev == 0), produce NaN output values.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 are included; points with maskvar <= 0 (or NaN) are excluded. This filter is applied alongside the NaN-rejection on the magnitudes.\n\nOutput column names follow the conventions of -stats:\n\n  PERCENTILERATIOS_amp_PCTp_PCTq_N\n  PERCENTILERATIOS_asym_PCTp_PCTq_N\n  PERCENTILERATIOS_medmeddev_over_stddev_N\n\nwhere p and q are written with two decimal places (e.g. PCT5.00, PCT97.50).  N is the 0-indexed command position in the pipeline.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-rescalesig",11) && strlen(c) == 11))
    {
      listcommands_noexit("-rescalesig",p,&s);
      printtostring(&s,"Rescale the magnitude uncertainties of each light curve so that Chi2 per dof is equal to 1 for every light curve. The rescale factor for each light curve will be included in the output table.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation of the chi2/dof. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-restorelc",10) && strlen(c) == 10))
    {
      listcommands_noexit("-restorelc",p,&s);
      printtostring(&s,"This command can be used in conjunction with the -savelc command to restore the light curve to a previous state. savenumber is 1, 2, 3, ... to restore the light curve to its state at the first, second, third ... call to -savelc. For example, suppose you want to try running TFA followed by LS on the light curve using 3 different template lists. A command string of the form: \"... -savelc -TFA trendlist1 ... -LS ... -restorelc 1 -TFA trendlist2 ... -LS ... -restorelc 1 -TFA trendlist3 ... -LS ...\" would accomplish this as each time \"-restorelc 1\" is called the light curve is restored to its form at the first -savelc command.\n\n");
      printtostring(&s,"If you only want to restore a subset of the light curve vectors, give the \"vars\" keyword, followed by a comma-separated list of light curve vectors to restore. Note that in this case the partial restoration will only proceed if the saved vectors are the same length as the current light curve. If not, vartools will print a warning to stderr and restoration will not occur for this light curve.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-restricttimes"))
    {
      listcommands_noexit("-restricttimes",p,&s);
      printtostring(&s,"This command is used to filter observations from the light curves based on the time values. If the optional keyword \"exclude\" is given, then specified times will be removed from the light curve(s), otherwise non-specified times will be removed. The times to include or exclude can be done either by specifying a range of times (keyword \"JDrange\" or \"JDrangebylc\"), by providing a list of times (\"JDlist\"), or by providing a list of string IDs (\"imagelist\"). If \"JDrange\" is used then the same range of times is set for all light curves. If \"JDrangebylc\" is used, then the user may specify a different minJD and/or maxJD for each light curve. The options here are \"fix\" to fix the parameter to a value given on the command-line, \"list\" to have the parameter read-in from the input light curve list (optionally giving the column number with the keyword \"column\", by default the next column in the list is used), \"fixcolumn\" to use a previously computed column from the output statistics file, or \"expr\" to set the value to an analytic expression which is evaluated for each light curve at the time this command is executed. If \"JDlist\" is used then the user should supply a file which contains a list of JDs in the first column. By default points with times not given in this file will be removed from all light curves, but if the \"exclude\" option is given, then the times in the file will be removed from the light curves. If \"imagelist\" is used then the user should supply a file which contains a list of string-IDs (image names) in the first column to use in selecting points from the light curves. If \"expr\" is used then the user should supply an analytic expression to be evaluated for each point in the light curve. Only points evaluating to a value greater than zero will be included (or excluded if the \"exclude\" keyword is used).  For example giving the command \"-restricttimes expr '(mag>9.0)&&(mag<9.5)'\" would restrict the light curve to only points in the range 9.0 < mag < 9.5, filtering out all other points.\n\nBy default this command will remove points from the light curve. If the \"markrestrict\" keyword is given, then the points will not be removed, but instead points that would have been removed will have markvar set to 0, while points that would be kept will have markvar set to 1. By default the program will ignore any prior values that may be set in the markvar variable. If the \"noinitmark\" keyword is given after the variable name, then the input var values will be taken as an initial clipping mask, and the command will only set var = 0 for any additional points that would be removed from the light curve. Note that the \"-restoretimes\" command cannot be used with a \"-restricttimes\" command for which the \"markrestrict\" keyword is given.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-restoretimes"))
    {
      listcommands_noexit("-restoretimes",p,&s);
      printtostring(&s,"Restore the observations in the light curve that were filtered out through a prior -restricttimes command. The value for prior_restricttimes_command should be set to the number of the -restricttimes command that you want to restore the times from, where prior_restricttimes_command=1 for the first -restricttimes command given on the command line, =2 for the second -restricttimes command, etc. The restored points are appended to the current light curve, and the light curve is then sorted by time. You can use the -restricttimes and -restoretimes commands to apply modifications to isolated portions of the light curve. Note that the \"-restoretimes\" command cannot be used with a \"-restricttimes\" command for which the \"markrestrict\" keyword is given.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-rms",4) && strlen(c) == 4))
    {
      listcommands_noexit("-rms",p,&s);
      printtostring(&s,"Calculate the rms of the light curves. The output will include RMS, the mean magnitude, the expected RMS and the number of points in the light curve.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-rmsbin",7) && strlen(c) == 7))
    {
      listcommands_noexit("-rmsbin",p,&s);
      printtostring(&s,"Similar to chi2bin, this calculates RMS after applying a moving mean filter.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included in the calculation, while others will be excluded.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-runlength",10) && strlen(c) == 10))
    {
      listcommands_noexit("-runlength",p,&s);
      printtostring(&s,"For each light curve, compute runs of consecutive points above the median, below the median, above k*MAD from the median, and below k*MAD from the median. A run is a maximal block of consecutive points, in time order, that all satisfy the condition.\n\nLet m be the median of the magnitude values and D = MAD = 1.483*median(|x-m|) their median absolute deviation, the same 1.483-scaled estimator reported by -stats, so the band m +/- k*D corresponds to roughly k Gaussian standard deviations. Four conditions are tracked, each on the points in time order: above (x > m), below (x < m), outhigh (x - m > k*D), and outlow (x - m < -k*D). The comparisons are strict, so a point exactly at the median is in band and breaks both the above and below runs. The two outlier conditions are sign-specific: a band excursion that crosses from the high side to the low side ends one run and begins another, and there is no combined sign-agnostic outlier run.\n\nFor each condition the command reports the length of the longest run, the number of runs, and the mean run length (the total number of satisfying points divided by the number of runs; reported as NaN when there are no runs). Points with NaN magnitudes, and -- when the \"maskpoints\" keyword is given -- points whose mask variable is <= 0, are removed before m and D are computed. The light curve is sorted in time before the scan if it is not already in time order.\n\nThe band half-width k defaults to 3.0 and may be given as a fixed value, or as \"var\" followed by the name of a light-curve-list variable, or as \"expr\" followed by an analytic expression evaluated per light curve.\n\nThe output columns are RUNLENGTH_ABOVE_MAXLEN_N, RUNLENGTH_ABOVE_NRUNS_N, RUNLENGTH_ABOVE_MEANLEN_N and the corresponding BELOW, OUTHIGH and OUTLOW triples, plus RUNLENGTH_MEDIAN_N (m), RUNLENGTH_MAD_N (the 1.483-scaled D) and RUNLENGTH_K_N (the k used), where N is the command number. When no point survives filtering the run statistics are reported as 0 / 0 / NaN and the median and MAD as NaN.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-savelc",7) && strlen(c) == 7))
    {
      listcommands_noexit("-savelc",p,&s);
      printtostring(&s,"This command can be used in conjunction with the -restorelc command to save a light curve and later restore it to this state. For example, suppose you want to try running TFA followed by LS on the light curve using 3 different template lists. A command string of the form: \"... -savelc -TFA trendlist1 ... -LS ... -restorelc 1 -TFA trendlist2 ... -LS ... -restorelc 1 -TFA trendlist3 ... -LS ...\" would accomplish this as each time \"-restorelc 1\" is called the light curve is restored to its form at the first -savelc command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-slopestats",11) && strlen(c) == 11))
    {
      listcommands_noexit("-slopestats",p,&s);
      printtostring(&s,"For each light curve, compute per-pair slope statistics over consecutive points after time-sorting (and optionally after binning). For pairs of consecutive points (t_i, m_i), (t_{i+1}, m_{i+1}) form the slope s_i = (m_{i+1} - m_i) / (t_{i+1} - t_i) and report:\n\n  median_abs_dmdt = median(|s_i|)\n  max_abs_dmdt    = max(|s_i|)\n  mad_dmdt        = 1.483 * median(|s_i - median(s_i)|)\n  frac_above_T    = #{ s_i : s_i - <s> > T*sigma } / N_pairs\n  frac_below_T    = #{ s_i : s_i - <s> < -T*sigma } / N_pairs\n\nfor each user-supplied threshold T.  <s> denotes the mean of the slopes; the deviation (s_i - <s>) is mean-centered regardless of the choice of sigma flavor.  Comparisons against T*sigma are strict (> and <).  The 1.483 factor on mad_dmdt calibrates the median absolute deviation to the Gaussian standard deviation in the large-N limit.\n\nBy default sigma is the sample standard deviation of the slopes (normalized by N_pairs - 1, matching vartools' stddev()).  If the optional \"useMAD\" keyword is given, sigma is set to 1.483 * median(|s_i - median(s_i)|) (= mad_dmdt) instead, which is more robust to heavy tails or outliers.\n\nThe optional \"threshold\" keyword takes a comma-separated list of T values (each must be strictly positive; duplicates are rejected at parse time).  The default is T=3.  Floating-point values are accepted.  For Gaussian-distributed slopes the expected one-tailed values are 0.1587, 0.00135, and 2.87e-7 for T=1, 3, and 5 respectively.\n\nThe optional \"bintime\" keyword takes a comma-separated list of bin sizes and produces one set of output columns per binsize.  bintime values are interpreted as MINUTES (assuming the light curve time axis is in days); the kernel divides each bintime by 1440 before binning.  This convention keeps the column-name suffix _BTX.XX (formatted with two decimal places) legible for the small fractional-day bin sizes typical of high-cadence survey work.  When bintime is given, the (NaN-rejected, mask-filtered) light curve is first binned: an unweighted average of (t, m) is taken within each bin, and the resulting binned light curve is then used to form consecutive-pair slopes.  Empty bins are skipped; singleton bins are kept as-is.  Each bin size in the list must be strictly positive; duplicates are rejected at parse time.\n\nThe optional \"binshift\" keyword (only valid in combination with \"bintime\") shifts the start of the first bin by a fraction of the binwidth: t0_bin = t[0] - binshift * binsize.  binshift is dimensionless, with 0 <= binshift < 1 (a value of 0.5 produces a half-bin shift, etc.).  The shift is applied per-binsize independently.\n\nThe optional \"maxgap\" keyword drops any consecutive pair whose time separation exceeds maxgap, which suppresses spurious large slopes spanning long observational gaps.  maxgap is interpreted in the same units as the light curve time axis (days, by convention).  When binning is in effect maxgap is applied to the binned light curve.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 are included; points with maskvar <= 0 (or NaN) are excluded.  This filter is applied alongside the NaN-rejection on the magnitudes.\n\nNaN magnitudes are dropped before any binning or pair-formation step.  If fewer than one pair survives the filter for a given binsize, the five stats are all reported as NaN for that binsize.  When sigma is zero (e.g. all slopes equal), the threshold fractions are reported as zero while the median/max/MAD remain well-defined.\n\nOutput column names are:\n\n  SLOPESTATS_median_abs_dmdt[_BTX.XX]_M\n  SLOPESTATS_max_abs_dmdt[_BTX.XX]_M\n  SLOPESTATS_mad_dmdt[_BTX.XX]_M\n  SLOPESTATS_frac_above_TY.YY[_BTX.XX]_M\n  SLOPESTATS_frac_below_TY.YY[_BTX.XX]_M\n\nwhere Y.YY is the threshold value, X.XX is the bin size (both formatted to two decimal places), and M is the 0-indexed command position in the pipeline.  The _BTX.XX segment is omitted entirely when no bintime is given.  When both threshold and bin appear, threshold is named first and bin second; all columns for a given binsize are emitted together (bin is the outer loop in the column registration).\n\nThe max_abs_dmdt statistic corresponds to the MaxSlope feature of Richards et al. 2011, ApJ, 733, 10.  The frac_above_T*sigma and frac_below_T*sigma statistics are slope-domain generalizations of the magnitude-domain Beyond1Std feature of the same paper, extended to a user-supplied list of T values and split into signed above/below counts.  The mad_dmdt statistic is the slope-domain analog of the magnitude-domain median absolute deviation (also defined in Richards et al. 2011, here with the Gaussian-calibrated 1.483 factor).  Cite Richards et al. 2011 if you use this command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-sortlc"))
    {
      listcommands_noexit("-sortlc",p,&s);
      printtostring(&s,"Sort the light curve. By default it will be sorted by time. Use the \"var\" keyword to specify a different variable to use for sorting. To sort the light curve in reverse, use the \"reverse\" keyword. Note that some commands require the light curve to be sorted by time. If any such command is called after calling -sortlc, the light curve will be re-sorted by time at the start of that subsequent command.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-SoftenedTransit",16) && strlen(c) == 16))
    {
      listcommands_noexit("-SoftenedTransit",p,&s);
      printtostring(&s,"Fit a Protopapas, Jimenez and Alcock transit model to the light curve. The initial parameters either come from bls if \"bls\" is specified, a blsfixper command if \"blsfixper\" is specified, otherwise they are entered directly in the command line as the values for P0 T0 etc. If mconst0 is < 0 then it will be estimated directly from the light curve. fitephem fiteta fitcval ... should be 1 or 0 depending on whether or not the corresponding parameter is allowed to vary. Here fitephem is used to fit both P and T0. Set correctlc to 1 to subtract the model from the light curve, set it to 0 to only perform the fit. omodel is a flag set to 1 or zero that can be used to output the model for the light curve, the output directory is then given in modeloutdir, the suffix \".softenedtransit.model\" will be appended to the filename. If fit_harm is 1 then simultaneously fit a harmonic series to the light curve. The period comes from either the last aov, the last ls, the last bls model or is specified in the command line as Pharm (you must type \"list\" and then the value), finally the number of harmonics and sub-harmonics must also be specified. Cite Protopapas, P., Jimenez, R., & Alcock, C. 2005, MNRAS, 362, 460 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-Starspot",9) && strlen(c) == 9))
    {
      listcommands_noexit("-Starspot",p,&s);
      printtostring(&s,"This command fits a single, circular, uniform temperature spot model to the light curve using the Dorren 1987 model. Use aov or ls to choose the initial period to be from AoV or LS, use \"list\" to specify the initial period in the input list (by default it will be the next available column, use the \"column\" keyword to specify the column), use \"fix\" to fix the period to a value given on the command line, or set the value to any previously computed statistic by giving \"fixcolumn\" and the name or number of the previously computed statistic. The other parameters are initial guesses as in Dorren 1987, mconst is the constant magnitude term. alpha0~=~spot radius is degrees, i0~=~stellar rotation axis inclination in degrees (90~=~rotation axis perpendicular to line-of-sight), chi0~=~spot latitude in degrees (0~=~equator, positive if spot center is between equator and pole), psi00~=~longitude of the spot center in degrees. Set mconst0 to a negative value to have the program automatically estimate the initial mconst. Note that here we take a~=~a_d/(pi~*~(1~-~mu_*~/~3)) and b~=~b_d/(pi~*~(1~-~mu_*~/~3)) where a_d and b_d are the a and b terms from Dorren 1987 (for the Sun at 5000 angstroms one could use a=0.0298 and b=0.08745). fitP... are flags denoting whether or not a parameter is to be varied. Set correctlc to 1 to subtract the model from the light curve, set it to 0 to only perform the fit. omodel is a flag set to 1 or zero that can be used to output the model for the light curve, the output directory is then given in modeloutdir, the suffix \".starspot.model\" will be appended to the filename. Cite Dorren 1987, ApJ, 320, 756 if you use this tool.\n\n");
      commandfound = 1;
    }
  if(all == 1 || !strcmp(c,"-stats"))
    {
      listcommands_noexit("-stats",p,&s);
      printtostring(&s,"Compute statistics on one or more light-curve vectors (e.g. t, mag, err). var1,var2,... is a comma-separated list of variable names to compute the statistics on. stats1,stats2,... is a comma-separated list of one or more statistics to compute for each variable (every statistic is computed for every variable). Available statistics include:\n");
      printtostring(&s,"\tmean\n");
      printtostring(&s,"\tweightedmean - mean of the vector weighted by the light curve uncertainties.\n");
      printtostring(&s,"\tmedian\n");
      printtostring(&s,"\twmedian - median vector weighted by light curve uncertainties\n");
      printtostring(&s,"\tstddev - standard deviation calculated with respect to the mean.\n");
      printtostring(&s,"\tmeddev - standard deviation calculated with respect to the median.\n");
      printtostring(&s,"\tmedmeddev - Median of the absolute deviations from the median.\n");
      printtostring(&s,"\tMAD - 1.483*medmeddev. For a gaussian distribution this equals stddev in the limit of large N.\n");
      printtostring(&s,"\tkurtosis\n");
      printtostring(&s,"\tskewness\n");
      printtostring(&s,"\tpct%f - %f percentile, where %f is a floating point number between 0 and 100. Here 0 corresponds to the minimum value and 100 to the maximum value in the vector.\n");
      printtostring(&s,"\twpct%f - percentile including light curve uncertainties as weights.\n");
      printtostring(&s,"\tmax - maximum value, equivalent to pct100.\n");
      printtostring(&s,"\tmin - minimum value, equivalent to pct0.\n");
      printtostring(&s,"\tsum - sum of all elements in the vector.\n\n");
      printtostring(&s,"Use the \"maskpoints\" keyword to provide a variable that indicates which points in the light curve to compute statistics for. Statistics will only be computed for points with maskvar > 0.\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-structurefunction",18) && strlen(c) == 18))
    {
      listcommands_noexit("-structurefunction",p,&s);
      printtostring(&s,"For each light curve, compute the ensemble structure function and optionally fit a damped-random-walk (DRW) model to it. Two estimators are supported, selected by the \"estimator\" keyword (default \"squared\"). Note that \"first-order\" and \"second-order\" are deliberately avoided here as descriptors of the two forms: those terms have opposite meanings in the Rutman 1978 / Simonetti 1985 time-series literature (where the order labels a polynomial-detrending differencing scheme) and in the AGN-variability literature (where they label the moment power of the difference). The two forms below are distinguished by what moment of |Delta m| they average.\n\nWith \"estimator squared\" the squared-difference form is used with bin-averaged noise subtraction:\n\n  SF^2(dt) = < (m_j - m_i)^2 >_pairs in bin  -  < sigma_i^2 + sigma_j^2 >_pairs in bin,    SF(dt) = sqrt(SF^2)\n\nwhere the averages are over all unordered pairs (i,j) of observations with lag |t_j - t_i| falling in the bin. This is the structure function D^(1)(tau) of Simonetti, Cordes and Heeschen 1985, ApJ, 296, 46 (their Equation A1 with M = 1, finite-sample estimator A8), with the noise correction of their Equation A13 generalised from homoscedastic to heteroscedastic measurement uncertainties. It is the form most directly tied to the DRW autocovariance derivation. Bins in which the noise-subtracted variance is non-positive are noise-dominated and reported as NaN.\n\nWith \"estimator mad\" the absolute-deviation form is used with per-pair noise subtraction:\n\n  V(dt) = < (sqrt(pi)/2) * |m_j - m_i|  -  sqrt(sigma_i^2 + sigma_j^2) >_pairs in bin\n\nThis is the form of Hughes, Aller and Aller 1992, ApJ, 396, 469 and Schmidt et al. 2010, ApJ, 714, 1194 (their Equation 2). The factor sqrt(pi)/2 converts the mean absolute deviation of a Gaussian into its standard deviation. This form is more robust to outliers than the squared-difference form, and stays real-valued at the noise floor (the per-pair noise subtraction inside the angle brackets gives a biased-low but real value as V approaches the noise level, rather than an undefined negative variance). It is biased low when the intrinsic variance V is comparable to or smaller than the photometric noise variance sigma_n^2 (the per-pair expectation is sqrt(V + sigma_n^2) - sqrt(sigma_n^2), which approaches sqrt(V) only when V >> sigma_n^2); bins whose averaged value goes non-positive are reported as NaN.\n\nBoth estimators recover the intrinsic per-lag standard deviation in the well-determined regime and admit the same DRW analytic structure function.\n\nThe \"bins\" keyword selects the bin geometry: \"log\" Nbins or \"linear\" Nbins lays out Nbins equally spaced bins between lagmin and lagmax (log-spaced and linearly spaced respectively); \"edges\" e1,e2,...,en uses an explicit list of strictly increasing bin edges (Nbins = n - 1). Nbins must be >= 2; explicit edges must all be > 0 and strictly increasing.\n\nThe \"lagrange\" keyword optionally fixes the lag-range edges for \"log\" / \"linear\" binning; otherwise lagmin defaults to the smallest consecutive time spacing in the (filtered) light curve and lagmax defaults to the full light-curve baseline. The \"lagrange\" keyword is ignored when \"edges\" binning is in effect, since the edge list spans the range explicitly.\n\nIf the \"fitDRW\" keyword is given, a damped-random-walk model is fit to the well-determined SF bins. The DRW is the continuous-time first-order autoregressive (CAR(1)) / Ornstein-Uhlenbeck process introduced for AGN optical variability by Kelly, Bechtold and Siemiginowska 2009, ApJ, 698, 895 (their Equation 1), with autocovariance C(dt) = sigma_long^2 * exp(-dt / tau), where tau is the relaxation (damping) time and sigma_long is the long-term standard deviation of the process. The corresponding analytic structure function follows from this autocovariance as\n\n  SF_DRW(dt) = SF_inf * sqrt( 1 - exp(-dt / tau) ),    SF_inf = sqrt(2) * sigma_long\n\nThis (SF_inf, tau) parameterisation is the one used by MacLeod et al. 2010, ApJ, 721, 1014; Kelly et al. themselves fit the CAR(1) model directly via a state-space likelihood (their Equations 6-13) rather than via the structure function.\n\nThe fit minimises chi^2 = sum [(SF_obs - SF_model) / sigma_SF]^2 over the bins with a finite SF, using a downhill simplex (Nelder-Mead) on (log SF_inf, log tau). The reported scalar amplitude is the MacLeod 2010 long-term magnitude standard deviation sigma_long = SF_inf / sqrt(2); to convert to Kelly's SDE driving-noise amplitude sigma_K (units mag * day^(-1/2)) use sigma_K = sigma_long * sqrt(2 / tau). Initial guesses for SF_inf and tau are derived from the data unless the user supplies \"sigma0\" (= sigma_long_init = SF_inf_init / sqrt(2)) or \"tau0\".\n\nThe \"lagrange\", \"sigma0\" and \"tau0\" parameters each accept a fixed value or a per-light-curve \"var\" / \"expr\" source.\n\nIf the \"save\" keyword is given, a structure-function aux file is written for each light curve, with the name <outdir>/<lcname>.sf and four columns (dt_center, SF, sigma_SF, n_pairs). Bins with n_pairs = 0 or noise-dominated SF are emitted with SF / sigma_SF = NaN.\n\nUse \"reportsfvalsintable\" followed by a comma-separated list of strictly increasing positive lag values e1,e2,...,en to also emit the SF curve values at those lags as scalar columns in the result table. For each requested lag e_k (k = 0..n-1), the kernel locates the SF bin that contains it and emits four scalar columns: STRUCTUREFUNCTION_DT_k_N (the actual bin centre), STRUCTUREFUNCTION_SF_k_N, STRUCTUREFUNCTION_SIGMA_SF_k_N, and STRUCTUREFUNCTION_NPAIRS_k_N. Requested lags that fall outside the lag range of a given light curve, or in a bin that has zero pairs or noise-dominated SF, are emitted as NaN / 0; the requested lag itself (e_k) is fixed across light curves, but the bin into which it falls and therefore the reported DT_k_N can differ between light curves when \"lagrange\" is auto-derived. Use \"reportsfvalsintable\" when you want a small fixed set of SF values per light curve for downstream selection or correlation analysis; use \"save\" when you want the full SF curve as a separate per-light-curve file.\n\nWhen \"fitDRW\" is in effect, the output columns are STRUCTUREFUNCTION_SIGMA_N (= sigma_long, the MacLeod 2010 long-term magnitude standard deviation), STRUCTUREFUNCTION_TAU_N (the DRW damping time-scale), STRUCTUREFUNCTION_CHI2_N (the fitted chi^2), STRUCTUREFUNCTION_DOF_N (number of well-determined bins minus 2), and STRUCTUREFUNCTION_CONVERGED_N (1 if the amoeba converged within tolerance and the fitted parameters are finite and positive, 0 otherwise). The scalar columns are reported as NaN / 0 when fewer than three well-determined bins are available, when the amoeba fails to converge, or when the fitted parameters are non-finite.\n\nA note on the per-bin error bar: sigma_SF is reported as a per-sample standard deviation propagated through N_eff = min(N_pairs, N_obs/2) effectively independent pairs. With N_obs surviving observations the maximum matching contains N_obs/2 disjoint pairs, so no bin can carry more than N_obs/2 fully independent pair-samples; the bound recovers the right ~SF / sqrt(N_obs) precision floor at long lags where every observation participates in many pairs across many bins. For \"squared\" the resulting expression is sigma_SF = SF / sqrt(2 N_eff) (standard Gaussian delta-method on the squared difference); for \"mad\" it is sigma_SF = SF / sqrt(N_eff / (pi/2 - 1)) (per-sample variance of the sqrt(pi)/2 scaled MAD for a Gaussian). The bound is conservative (the true effective sample size lies between min(N_pairs, N_obs/2) and N_pairs depending on how clustered the participating points are in time) but produces well-behaved chi^2 weighting and DRW fit recovery on simulated DRW data.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points with maskvar > 0 will be included; others will be excluded.\n\nCite Hughes, Aller and Aller 1992, ApJ, 396, 469 and Schmidt et al. 2010, ApJ, 714, 1194 if you use \"estimator mad\"; cite Simonetti, Cordes and Heeschen 1985, ApJ, 296, 46 if you use \"estimator squared\". In either case cite Kelly, Bechtold and Siemiginowska 2009, ApJ, 698, 895 and MacLeod et al. 2010, ApJ, 721, 1014 if you use \"fitDRW\".\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-SYSREM",7) && strlen(c) == 7))
    {
      listcommands_noexit("-SYSREM",p,&s);
      printtostring(&s,"Run the SYSREM algorithm to identify and remove trends from an ensemble of light curves. If this command is used, the -readall option will automatically be set. Also, if this command is used then one must have as input a light curve list. A total of Ninput_color + Ninput_airmass trends will be searched for. Ninput_color of these will have the colors set initially, Ninput_airmass will have the airmass terms set initially. The initial color terms will be read in as additional columns in the input light curve list, there must be Ninput_color of these columns (by default they will be read starting from the next available column, use the \"column\" keyword to specify the column for the first color term, subsequent terms will be read in order from the following columns). The initial_airmass_file gives a list of the initial airmass trends to use, the first column is JD (or the string-ids for the -matchstringid option) and the subsequent Ninput_airmass columns are the initial airmass trends. As implemented this routine first filters the trends with the airmass terms specified initially and then filters the trends with the color terms specified initially. sigma_clip1 is the sigma clipping used in calculating the mean magnitudes for the light curves. sigma_clip2 is the sigma clipping used in determining whether or not points contribute to the airmass or color terms when doing the fit. Any points with magnitude less than saturation will not contribute. omodel is a flag that is 1 or zero for outputing the model light curves, the output directory is given in model_outdir, the suffix \".sysrem.model\" will be appended to the filename. The format for the model light curve is: JD mag mag_model sig clip, where clip is either 1 if the point was included in determining the trends or 0 if it wasn't. otrends is a flag that is 1 or zero for outputing the final trends. These will be output to the file trend_outfile, the first column is the JD and subsequent columns are for each trend signal. If you use this command, be sure to cite Tamuz, Mazeh and Zucker (2005, MNRAS, 356, 1466).\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-TFA",4) && strlen(c) == 4))
    {
      listcommands_noexit("-TFA",p,&s);
      printtostring(&s,"Run the Trend Filtering Algorithm on the light curves.\n\nThe trendlist is a file containing a list of light curves to be used as trends, it has the format: trendname trendx trendy, where trendname is the file name and trendx and trendy are the coordinates of the trend star. The trend light curves can either be white-space delimited ASCII text files, or they can be binary fits tables. You can optionally specify the readformat for the light curves in the trendlist, by default Nskip is 0, jdcol is 1 and magcol is 2. If the trend light curves are in binary fits format you can optionally give the column names (given by the TTYPE keywords in the fits table header) rather than the column numbers for jdcol and/or magcol. Note that if -matchstringid is set then the JDs of the trend light curves are not read-in and instead jdcol corresponds to the column storing the string-ids for point matching between light curves.\n\nUse the optional \"trend_coeff_priors\" keyword to provide a file containing a list of Gaussian priors to apply to the trend coefficients that are optimized by the TFA algorithm. The file should be in white-space-delimited ASCII text format, with three columns: trendname prior_mean_value prior_standard_deviation. The trendname should be the same as it appears for the template in trendlist, while the prior_mean_value and prior_standard_deviation are the Gaussian mean and standard deviations of the prior to assume for that coefficient. Not all trends need to appear in the trend_coeff_prior_file, those not appearing will not have a prior imposed. By default vartools assumes uniform weighting for all points in a light curve which leads to much faster processing when applied to a large collection of light curves. This assumption poses a challenge for handling trend priors. By default all light curve points will be assigned unit weight, while the trend coefficient prior values will have weight 1.0/prior_standard_deviation. If the optional \"use_lc_errors\" keyword is given, then individual light curve points will be weighted by 1.0/err[i] where err[i] is the input light curve uncertainty at time i. This is the correct way to handle the weighting, but leads to much slower processing when applied to large numbers of light curves. If the optional \"weight_by_template_stddev\" keyword is given, then the light curve points will be weighted by 1.0/ave_template_stddev where ave_template_stddev is the average standard deviation of the trend vectors. The processing will not be slowed down in this case, but it only makes sense if the average trend standard deviation is comparable to the uncertainty in the light curve being processed.\n\ndates_file is a file giving all the dates in the second column, the unique string-ids are read-in from the first column if the -matchstringid option is used (it is the same format as the dates file for the ISIS image subtraction program where the first column is the filename and the second is JD).\n\nTrend stars within pixelsep of the light curve in question will not be used in detrending the light curve. To you this routine you need an input light curve list, the x and y positions of each light curve must be given as columns in the list. By default these are the next available columns, use the \"xycol\" keyword to specify the columns.\n\ncorrectlc is a flag that is 0 or 1 indicating whether the light curves passed to the next command should have the tfa applied.\n\nocoeff is a flag to denote whether or not to output the list of coefficients for each trend for a given light curve, if set to 1 then they will be output to coeff_outdir with \".tfa.coeff\" appended to the end of the filename.\n\nomodel is a flag set to 1 or zero that can be used to output the tfa model for the light curve, the output directory is then given in model_outdir, the suffix \".tfa.model\" will be appended to the filename.\n\nBy default the TFA process will filter 5 sigma outliers from each light curve before fitting the trend coefficients (the trend model is still evaluated and subtracted from the light curve at these points). To change the clipping value use the \"clip\" keyword followed by the clipping level. Use the \"usemedian\" and/or \"useMAD\" to use the median and/or MAD statistics for the clipping. To exclude a specific set of points from the trend coefficient fit (while still evaluating the model for those points) use the \"fitmask\" keyword, and supply a vector that is set to 1 for points to include in the fit, and 0 for points to exclude. Use the \"outfitmask\" keyword to return, in the specified variable, flags indicating whether points were included or not included in the TFA fit. The variable will be set to 1 for points that are included in the fit, and 0 for those that are not included.\n\nUse the optional \"refmag\" keyword to reset the level of the corrected light curve to a reference magnitude. This requires correctlc to be set to 1. After the correction is applied, a uniform offset is added to every point so that the mean of the corrected light curve equals the specified value. The value may be given as a fixed number, or, using the \"var\" or \"expr\" keywords, as the name of an existing light-curve variable or an analytic expression evaluated per light curve. If the optional \"usemedian\" keyword is given, the median rather than the mean of the corrected light curve is set to the reference magnitude.\n\nIf you use this routine be sure to cite Kovacs, Bakos and Noyes, 2005, MNRAS, 356, 557\n\n");
      commandfound = 1;
    }
  if(all == 1 || (!strncmp(c,"-TFA_SR",7) && strlen(c) == 7))
    {
      listcommands_noexit("-TFA_SR",p,&s);
      printtostring(&s,"Run the Trend Filtering Algorithm in signal reconstruction mode on the light curves (i.e. iteratively filter the light curve and fit a simple signal to the light curve). In addition to the parameters used by the -TFA command, this command allows for simulataneously decorrelating the light curve against additional light curve specific signals. This is useful, for example, if one wishes to do EPD (external parameter decorrelation) and TFA on a high-amplitude variable star. To do this, specify \"decorr\", the iterativeflag is 1 if the decorrelation and the TFA will be done iteratively (this is faster) or 0 if they will be done simultaneously (more correct, but slower). The Nlcterms, lccolumn and lcorder terms are the same as for the -decorr command. Any global signals to decorrelate against should just be included in the TFA trendlist. Other parameters that are different from the -TFA command include: \"dotfafirst\" is a flag that is 0 or 1, if the flag is 1 then TFA will be applied to the input light curve first and the signal will then be determined on the residual in each iteration, if it is 0 then the signal is determined and subtracted from the light curve and TFA is applied to the residual in each iteration. The iterations will stop once the fractional change in the RMS is less than \"tfathresh\" or if the number of iterations reaches \"maxiter\". The model signal is either taken to be the mean value of the binned light curve (specify \"bins\" and then the number of bins to use), it is a fixed signal form read in from a file (specify \"signal\" and then a filename), or it is a Fourier series that is simultaneously fit to the light curve with TFA (specify \"harm\"). If binning is used, then you can specify \"period\" to make the binning phase-binning, and then specify where the period should be read from. If \"list\" is used then the period is read from the input light curve list (by default it is taken from the next available column, use the \"column\" keyword to specify the column), if \"fix\" is used then the period is fixed to the specified period value for all light curves. If \"signal\" is used, then the filename will be a file containing a list of signal files, one file for each light curve, with each signal file containing the signal in the second column. The quantity a*signal + b is fit to the light curve, where a and b are free parameters. If \"harm\" is used, then the signal will be a Fourier series that is fit simultaneously to the light curve with TFA. In this case there is no TFA iteration. Nharm is the number of harmonics in addition to the fundamental to include in the fourier series, Nsubharm is the number of subharmonics. If \"period\" is specified then period for the fourier series will be taken from the specified source. If \"period\" is not specified then the period for the Fourier series will be set to the time-span of the observations.\n\nBy default the TFA-SR process will filter 5 sigma outliers from each light curve before fitting the trend coefficients (the trend model is still evaluated and subtracted from the light curve at these points). To change the clipping value use the \"clip\" keyword followed by the clipping level. Use the \"usemedian\" and/or \"useMAD\" to use the median and/or MAD statistics for the clipping. To exclude a specific set of points from the trend coefficient fit (while still evaluating the model for those points) use the \"fitmask\" keyword, and supply a vector that is set to 1 for points to include in the fit, and 0 for points to exclude. Use the \"outfitmask\" keyword to return, in the specified variable, flags indicating whether points were included or not included in the TFA fit. The variable will be set to 1 for points that are included in the fit, and 0 for those that are not included.\n\nUse the optional \"refmag\" keyword to reset the level of the corrected light curve to a reference magnitude. This requires correctlc to be set to 1. After the correction is applied, a uniform offset is added to every point so that the mean of the corrected light curve equals the specified value. The value may be given as a fixed number, or, using the \"var\" or \"expr\" keywords, as the name of an existing light-curve variable or an analytic expression evaluated per light curve. If the optional \"usemedian\" keyword is given, the median rather than the mean of the corrected light curve is set to the reference magnitude.\n\nIf you use this routine be sure to cite Kovacs, Bakos and Noyes, 2005, MNRAS, 356, 557\n\n");
      commandfound = 1;
    }
  if(all || (!strcmp(c,"-wwz")))
    {
      listcommands_noexit("-wwz",p,&s);
      printtostring(&s,"Run the Weighted Wavelet Z-Transform as defined by Foster, 1996, AJ, 112, 1709 using an abbreviated Morlet wavelet given by f(z)=exp(i*2*pi*f*(t-tau)-c*(2*pi*f)^2*(t-tau)^2). The wavelet transform will be calculated for frequencies from maxfreq. Give the \"maxfreq\" keyword and then either the maximum frequency (in cycles per day) to consider, or use \"auto\" to 1.0/(2.0*delmin) where delmin is the minimum time seperation between consecutive points in the light curve. The frequency sampling will be given by freqsamp/T where T is the time base-line spanned by the light curve. Use the \"freqsamp\" keyword to give the value of freqsamp. The wavelet transform will also be calculated for time-shifts between tau0 and tau1 in step-sizes of dtau. In each case you may either specify the value to use for that parameter or give \"auto\". If you use \"auto\" for tau0, it will use the minimum time in the light curve. If you use \"auto\" for tau1, it will use the maximum time in the light curve. If you use \"auto\" for dtau, it will use delmin.  By default this routine assumes c=(1/(8*pi^2)). You may change this value by giving the \"c\" keyword and then providing the value.  The routine will output on the ascii table the maximum value of the Z-transform, together with the corresponding frequency, power, amplitude, effective number of points, time-shifts and local mean light curve value. It will also output the median value over all time-shifts of the maximum Z at each time-shift, the median frequency, power, amplitude, effective number of points, and average magnitude. To output the full wavelet transform (at each trial time-shift and frequency) give the \"outfulltransform\" keyword followed by the directory to output these to.");
#ifdef USECFITSIO
      printtostring(&s," You may output these as multi-extension fits image files by giving the \"fits\" keyword.");
#endif
      printtostring(&s," If you give the \"pm3d\" keyword then a blank line will be included after each Time-step scan. The output data file is then in the format expected by the gnuplot pm3d plotting style.");
      printtostring(&s," By default these will be output to files named outdir/lcname.wwz, where lcname is the basename of the input light curve file. You can optionally modify the naming convention using the \"format\" keyword (see the \"nameformat\" option to the -o command for syntax). To output the transform that maximizes Z over frequencies as a function of time-shift, give the \"outmaxtransform\" keyword followed by the directory to output these to. By default these will be output to files named outdir/lcname.mwwz. You can optionally modify the naming convention using the \"format\" keyword.\n\nOptionally use the \"maskpoints\" keyword and provide the name of a vector to mask out points in the light curve from the calculation. Points in each light curve with maskvar > 0 will be included in the calculation, while others will be excluded.\n\nIf you use this routine cite Foster, 1996, AJ, 112, 1709.\n\n");
      commandfound = 1;
    }
  if(s.s != NULL)
    {
      if(all) {
	printf("%s", s.s);
      }
      else
	fprintf(stderr, "%s", s.s);
    }
#ifdef DYNAMICLIB
    if(CheckIfUserCommandHelpIsCalled(p, all, c))
      commandfound = 1;
    /*
    for(i=0; i < p->NUserLib; i++) {
      if(all == 1 || (!strcmp(c,p->UserLib[i].commandname)))
	{
	  if(all) {
	    p->UserLib[i].ShowSyntax_function(stdout);
	    fprintf(stdout,"\n");
	    p->UserLib[i].ShowHelp_function(stdout);
	    fprintf(stdout,"\n");
	  }
	  else {
	    p->UserLib[i].ShowSyntax_function(stderr);
	    fprintf(stderr,"\n");
	    p->UserLib[i].ShowHelp_function(stderr);
	    fprintf(stderr,"\n");
	  }
	  commandfound = 1;
	}
    }*/
      
#endif
  if(s.s != NULL)
    free(s.s);
  if(!commandfound)
    vt_error2(ERR_HELP_BADCOMMAND,c);
  exit(ERR_USAGE);
}
