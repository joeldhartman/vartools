#! /bin/bash

function ReportVartoolsError () {
    local testexamplenumber=$1
    local testcommand=$2
    local output1=$3
    local expectedoutput=$4
    local exitstatus=$5

        cat > /dev/stderr <<EOF
Unit test exited with error code $exitstatus for test number $testexamplenumber

Testcommand:
------------
EOF
       cat $testcommand > /dev/stderr
       cat > /dev/stderr <<EOF

Expected output:
----------------
EOF
       cat $expectedoutput > /dev/stderr
        cat > /dev/stderr <<EOF

Actual output:
--------------
EOF
       cat $output1 > /dev/stderr
       rm $expectedoutput $output1 $testcommand
       exit 1;
}


function CompareOutput () {
    local testexamplenumber=$1
    local testcommand=$2
    local output1=$3
    local expectedoutput=$4

    diff $output1 $expectedoutput > /dev/null || (
        cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testexamplenumber

Testcommand:
------------
EOF
       cat $testcommand > /dev/stderr
       cat > /dev/stderr <<EOF

Expected output:
----------------
EOF
       cat $expectedoutput > /dev/stderr
        cat > /dev/stderr <<EOF

Actual output:
--------------
EOF
       cat $output1 > /dev/stderr
       rm $expectedoutput $output1 $testcommand
       exit 1;
   )
   return 0
}

if (( $# != 1 )) ; then
cat > /dev/stderr <<EOF
Usage: $0 VARTOOLSBINARY

where VARTOOLSBINARY is the path to vartools binary to test
EOF
exit 1
fi

VARTOOLS=$1

goodout=$(mktemp /tmp/vartools_unittest.XXXXXX)
testout=$(mktemp /tmp/vartools_unittest.XXXXXX)
testc=$(mktemp /tmp/vartools_unittest.XXXXXX)

# -addnoise example 1
testnumber=1
echo "$testnumber. Testing -addnoise example 1" > /dev/stderr

cat > $testc <<EOF
gawk '{print \$1, 0., 0.005}' EXAMPLES/1 | \
./vartools -i - -header -randseed 1 \
    -addnoise wavelet gamma fix 0.99 sig_red fix 0.005 sig_white fix 0.005 \
    -o EXAMPLES/OUTDIR1/noisesim.txt
EOF

cat > $goodout <<EOF
#Name
stdin
EOF

gawk '{print $1, 0., 0.005}' EXAMPLES/1 | \
$VARTOOLS -i - -header -randseed 1 \
    -addnoise wavelet gamma fix 0.99 sig_red fix 0.005 sig_white fix 0.005 \
    -o EXAMPLES/OUTDIR1/noisesim.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -addnoise example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -addnoise example 2" > /dev/stderr

cat > $testc <<EOF
gawk '{print \$1, 0., 0.005}' EXAMPLES/1 | \
./vartools -i - -header -randseed 1 \
    -addnoise squareexp rho fix 0.01 sig_red fix 0.005 sig_white fix 0.001 \
    -o EXAMPLES/OUTDIR1/noisesim.txt
EOF

cat > $goodout <<EOF
#Name
stdin
EOF

gawk '{print $1, 0., 0.005}' EXAMPLES/1 | \
$VARTOOLS -i - -header -randseed 1 \
    -addnoise squareexp rho fix 0.01 sig_red fix 0.005 sig_white fix 0.001 \
    -o EXAMPLES/OUTDIR1/noisesim.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -alarm example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -alarm example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -header -alarm
EOF

cat > $goodout <<EOF
#Name Alarm_0
EXAMPLES/2 168.89337
EOF

$VARTOOLS -i EXAMPLES/2 -header -alarm \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -aov example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -aov example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \
    -aov Nbin 20 0.1 10. 0.1 0.01 5 1 EXAMPLES/OUTDIR1 \
        whiten clip 5. 1
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
Period_1_0         =     1.23583047
AOV_1_0            = 18330.55450
AOV_SNR_1_0        = 7260.34519
AOV_NEG_LN_FAP_1_0 = 7633.23914
Period_2_0         =     0.13011657
AOV_2_0            =  45.37532
AOV_SNR_2_0        =  20.21064
AOV_NEG_LN_FAP_2_0 = 339.21684
Period_3_0         =     0.17657032
AOV_3_0            =  49.35941
AOV_SNR_3_0        =  27.39833
AOV_NEG_LN_FAP_3_0 = 368.38239
Period_4_0         =     0.12675512
AOV_4_0            =  15.24895
AOV_SNR_4_0        =   7.57564
AOV_NEG_LN_FAP_4_0 = 103.14339
Period_5_0         =     0.12056969
AOV_5_0            =  16.69317
AOV_SNR_5_0        =   9.40720
AOV_NEG_LN_FAP_5_0 = 115.00693

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -aov Nbin 20 0.1 10. 0.1 0.01 5 1 EXAMPLES/OUTDIR1 \
        whiten clip 5. 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -aov_harm example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -aov_harm example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \
    -aov_harm 1 0.1 10. 0.1 0.01 2 1 EXAMPLES/OUTDIR1 \
        whiten clip 5. 1
EOF

cat > $goodout <<EOF
Name                     = EXAMPLES/2
Period_1_0               =     1.23533969
AOV_HARM_1_0             =    592360
AOV_HARM_SNR_1_0         =   97480.2
AOV_HARM_NEG_LOG_FAP_1_0 =   9730.81
Mean_AOV_HARM_1_0        =   6.36347
RMS_AOV_HARM_1_0         =   6.07665
Period_2_0               =     0.49981672
AOV_HARM_2_0             =   67.3973
AOV_HARM_SNR_2_0         =   14.1748
AOV_HARM_NEG_LOG_FAP_2_0 =   60.3343
Mean_AOV_HARM_2_0        =   4.65647
RMS_AOV_HARM_2_0         =   4.42623

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -aov_harm 1 0.1 10. 0.1 0.01 2 1 EXAMPLES/OUTDIR1 \
        whiten clip 5. 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -PDM step + whiten + clip + fixperiodSNR (kitchen-sink for the binned variant)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -PDM step example (whiten + clip + fixperiodSNR)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -PDM step Nbin 20 0.1 10. 0.1 0.01 5 1 EXAMPLES/OUTDIR1 \\
        clip 5. 1 whiten fixperiodSNR fix 1.23
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
PDM_Period_1_0             =     1.23533969
PDM_Theta_1_0              =   0.00921
PDM_SNR_1_0                =  17.42831
PDM_NEG_LN_FAP_1_0         = 7661.36542
Mean_PDM_Theta_1_0         =   0.95440
RMS_PDM_Theta_1_0          =   0.05423
PDM_Period_2_0             =     0.41177659
PDM_Theta_2_0              =   0.74208
PDM_SNR_2_0                =  14.52558
PDM_NEG_LN_FAP_2_0         = 445.63998
Mean_PDM_Theta_2_0         =   0.96921
RMS_PDM_Theta_2_0          =   0.01564
PDM_Period_3_0             =     0.13003471
PDM_Theta_3_0              =   0.73551
PDM_SNR_3_0                =  21.09527
PDM_NEG_LN_FAP_3_0         = 460.06408
Mean_PDM_Theta_3_0         =   0.97450
RMS_PDM_Theta_3_0          =   0.01133
PDM_Period_4_0             =     0.12051363
PDM_Theta_4_0              =   0.89627
PDM_SNR_4_0                =  10.07335
PDM_NEG_LN_FAP_4_0         = 142.51052
Mean_PDM_Theta_4_0         =   0.97893
RMS_PDM_Theta_4_0          =   0.00821
PDM_Period_5_0             =     1.23583047
PDM_Theta_5_0              =   0.93104
PDM_SNR_5_0                =   6.27604
PDM_NEG_LN_FAP_5_0         =  83.29278
Mean_PDM_Theta_5_0         =   0.98118
RMS_PDM_Theta_5_0          =   0.00799
PDM_PeriodFix_0            =     1.23000000
PDM_Theta_PeriodFix_0      =   0.03920
PDM_SNR_PeriodFix_0        =  16.87531
PDM_NEG_LN_FAP_PeriodFix_0 = 5276.51053

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -PDM step Nbin 20 0.1 10. 0.1 0.01 5 1 EXAMPLES/OUTDIR1 \
        clip 5. 1 whiten fixperiodSNR fix 1.23 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -PDM linterp (cuvarbase-style linear interpolation)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -PDM linterp example" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -PDM linterp Nbin 8 0.1 10. 0.1 0.01 3 1 EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
PDM_Period_1_0     =     1.23533969
PDM_Theta_1_0      =   0.01007
PDM_SNR_1_0        =  25.41518
PDM_NEG_LN_FAP_1_0 = 7575.47185
PDM_Period_2_0     =     1.23430983
PDM_Theta_2_0      =   0.01051
PDM_SNR_2_0        =  25.40352
PDM_NEG_LN_FAP_2_0 = 7504.80798
PDM_Period_3_0     =     5.12387576
PDM_Theta_3_0      =   0.24953
PDM_SNR_3_0        =  19.06841
PDM_NEG_LN_FAP_3_0 = 2271.59452
Mean_PDM_Theta_0   =   0.96899
RMS_PDM_Theta_0    =   0.03773

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -PDM linterp Nbin 8 0.1 10. 0.1 0.01 3 1 EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -PDM multicover Nb=8 Nc=2 (Stellingwerf 1978 phase-shifted bin sets)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -PDM multicover example" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -PDM multicover Nbin 8 Nc 2 0.1 10. 0.1 0.01 3 1 EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
PDM_Period_1_0     =     1.23583047
PDM_Theta_1_0      =   0.04353
PDM_SNR_1_0        =  24.17856
PDM_NEG_LN_FAP_1_0 = 5156.62302
PDM_Period_2_0     =     1.23617277
PDM_Theta_2_0      =   0.04393
PDM_SNR_2_0        =  24.16814
PDM_NEG_LN_FAP_2_0 = 5141.53737
PDM_Period_3_0     =     1.23627201
PDM_Theta_3_0      =   0.04427
PDM_SNR_3_0        =  24.15924
PDM_NEG_LN_FAP_3_0 = 5128.78059
Mean_PDM_Theta_0   =   0.96911
RMS_PDM_Theta_0    =   0.03828

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -PDM multicover Nbin 8 Nc 2 0.1 10. 0.1 0.01 3 1 EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -PDM tophat (binless variant; narrow period range to keep O(N^2) tractable)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -PDM tophat example" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -PDM tophat dphi 0.05 0.5 2. 0.5 0.05 2 1 EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
PDM_Period_1_0     =     1.23616481
PDM_Theta_1_0      =   0.00518
PDM_SNR_1_0        =   6.04755
PDM_NEG_LN_FAP_1_0 = 8677.09428
PDM_Period_2_0     =     1.24334228
PDM_Theta_2_0      =   0.07385
PDM_SNR_2_0        =   5.55584
PDM_NEG_LN_FAP_2_0 = 4285.07168
Mean_PDM_Theta_0   =   0.84974
RMS_PDM_Theta_0    =   0.13965

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -PDM tophat dphi 0.05 0.5 2. 0.5 0.05 2 1 EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -FTP fitlc kitchen-sink (clip + whiten + fixperiodSNR + bootstrap; H=6 -> auto picks brute)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FTP fitlc example (whiten + clip + fixperiodSNR + bootstrap)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -randseed 1 -oneline -ascii \\
    -FTP fitlc EXAMPLES/2 ascii 1 2 3 5 1.235 \\
         0.1 2.0 0.1 0.01 3 1 EXAMPLES/OUTDIR1 \\
         clip 5. 1 whiten fixperiodSNR fix 1.23 bootstrap 50
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
FTP_Period_1_0             =     1.23533969
FTP_Power_1_0              =  0.997292
FTP_SNR_1_0                =  52.14676
FTP_NegAmp_1_0             =  0
FTP_Theta_1_0              =   0.225002
Mean_FTP_Power_1_0         =  0.014503
RMS_FTP_Power_1_0          =  0.018847
FTP_NEG_LN_FAP_1_0         = 6149.56719
FTP_Period_2_0             =     0.50066949
FTP_Power_2_0              =  0.029086
FTP_SNR_2_0                =   9.73551
FTP_NegAmp_2_0             =  0
FTP_Theta_2_0              =   1.389912
Mean_FTP_Power_2_0         =  0.002899
RMS_FTP_Power_2_0          =  0.002690
FTP_NEG_LN_FAP_2_0         =  26.40274
FTP_Period_3_0             =     1.03998832
FTP_Power_3_0              =  0.014850
FTP_SNR_3_0                =   5.63535
FTP_NegAmp_3_0             =  0
FTP_Theta_3_0              =   0.891631
Mean_FTP_Power_3_0         =  0.002348
RMS_FTP_Power_3_0          =  0.002218
FTP_NEG_LN_FAP_3_0         =  11.24951
FTP_PeriodFix_0            =     1.23000000
FTP_Power_PeriodFix_0      =  0.966744
FTP_SNR_PeriodFix_0        =  50.52585
FTP_NegAmp_PeriodFix_0     =  0
FTP_Theta_PeriodFix_0      =   5.459909
FTP_NEG_LN_FAP_PeriodFix_0 = 3538.62647

EOF

$VARTOOLS -i EXAMPLES/2 -randseed 1 -oneline -ascii \
    -FTP fitlc EXAMPLES/2 ascii 1 2 3 5 1.235 \
         0.1 2.0 0.1 0.01 3 1 EXAMPLES/OUTDIR1 \
         clip 5. 1 whiten fixperiodSNR fix 1.23 bootstrap 50 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -FTP file template-source mode + method brute (H=1 pure-cosine template)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FTP file template + method brute" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -FTP file EXAMPLES/2.ftptemplate 0.1 2.0 0.1 0.01 2 0 \\
         method brute
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
FTP_Period_1_0     =     1.23533969
FTP_Power_1_0      =  0.997214
FTP_SNR_1_0        =  52.34578
FTP_NegAmp_1_0     =  0
FTP_Theta_1_0      =   2.848311
FTP_NEG_LN_FAP_1_0 = 9730.84827
FTP_Period_2_0     =     1.24227410
FTP_Power_2_0      =  0.938111
FTP_SNR_2_0        =  49.19779
FTP_NegAmp_2_0     =  1
FTP_Theta_2_0      =   0.878884
FTP_NEG_LN_FAP_2_0 = 4599.21147
Mean_FTP_Power_0   =  0.014436
RMS_FTP_Power_0    =  0.018775

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -FTP file EXAMPLES/2.ftptemplate 0.1 2.0 0.1 0.01 2 0 \
         method brute \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -FTP inline template-source mode + noerr + posamponly + maskpoints
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FTP inline template + noerr + posamponly + maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -expr 'mask=1' \\
    -FTP inline 1 0.7 0.0 0.2 0.0 \\
         0.1 2.0 0.1 0.01 2 0 \\
         noerr posamponly maskpoints mask
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
FTP_Period_1_1     =     1.23583047
FTP_Power_1_1      =  0.927988
FTP_SNR_1_1        =  63.96991
FTP_NegAmp_1_1     =  0
FTP_Theta_1_1      =   1.119990
FTP_NEG_LN_FAP_1_1 = 4348.50074
FTP_Period_2_1     =     1.24205364
FTP_Power_2_1      =  0.881964
FTP_SNR_2_1        =  60.76213
FTP_NegAmp_2_1     =  0
FTP_Theta_2_1      =   1.974284
FTP_NEG_LN_FAP_2_1 = 3530.66532
Mean_FTP_Power_1   =  0.010171
RMS_FTP_Power_1    =  0.014348

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -expr 'mask=1' \
    -FTP inline 1 0.7 0.0 0.2 0.0 \
         0.1 2.0 0.1 0.01 2 0 \
         noerr posamponly maskpoints mask \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -FTP filelist template-source mode (per-LC template path read from input list)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FTP filelist mode via -l input list" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_ftp -header -ascii \\
    -FTP filelist column 2 0.1 2.0 0.1 0.01 2 0
EOF

cat > $goodout <<EOF
#Name FTP_Period_1_0 FTP_Power_1_0 FTP_SNR_1_0 FTP_NegAmp_1_0 FTP_Theta_1_0 FTP_NEG_LN_FAP_1_0 FTP_Period_2_0 FTP_Power_2_0 FTP_SNR_2_0 FTP_NegAmp_2_0 FTP_Theta_2_0 FTP_NEG_LN_FAP_2_0 Mean_FTP_Power_0 RMS_FTP_Power_0
EXAMPLES/2     1.23533969  0.997205  52.36389  0   2.851575 9725.52032     1.24227410  0.938042  49.21161  0   4.029896 4597.37373  0.014433  0.018768
EXAMPLES/3     1.14782073  0.034710  11.18858  1   0.580350  54.61598     1.14814991  0.034693  11.18264  0   1.070191  54.58580  0.002568  0.002873
EOF

$VARTOOLS -l EXAMPLES/lc_list_ftp -header -ascii \
    -FTP filelist column 2 0.1 2.0 0.1 0.01 2 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -matchedfilter named gauss + window + whiten + maskpoints (kitchen sink)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -matchedfilter template gauss + window + whiten + maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -expr 'mask=1' \\
    -matchedfilter template gauss 0.5 2.0 mode window signs both 3 0 \\
        min_separation 0.5 whiten maskpoints mask
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
MatchedFilter_Time_1_1      =   53730.432890000
MatchedFilter_SNR_1_1       = 1089.23988
MatchedFilter_Amplitude_1_1 =    0.0898513
MatchedFilter_Time_2_1      =   53742.262190000
MatchedFilter_SNR_2_1       = -814.09733
MatchedFilter_Amplitude_2_1 =   -0.0730215
MatchedFilter_Time_3_1      =   53735.302880000
MatchedFilter_SNR_3_1       = 729.10371
MatchedFilter_Amplitude_3_1 =    0.0733817
MatchedFilter_Mean_SNR_1    =   0.24496
MatchedFilter_RMS_SNR_1     = 537.22078

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -expr 'mask=1' \
    -matchedfilter template gauss 0.5 2.0 mode window signs both 3 0 \
        min_separation 0.5 whiten maskpoints mask \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -matchedfilter named box + window + signs negative on EXAMPLES/3.transit
testnumber=$((testnumber+1))
echo "$testnumber. Testing -matchedfilter template box + signs negative recovers transit" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline -ascii \\
    -matchedfilter template box 0.083 0.5 mode window signs negative 1 0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/3.transit
MatchedFilter_Time_1_0      =   53727.183210000
MatchedFilter_SNR_1_0       = -61.49018
MatchedFilter_Amplitude_1_0 =    -0.007167
MatchedFilter_Mean_SNR_0    = -11.72187
MatchedFilter_RMS_SNR_0     =  12.42548

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline -ascii \
    -matchedfilter template box 0.083 0.5 mode window signs negative 1 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -matchedfilter nfft mode (smooth template; cross-check vs window)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -matchedfilter template gauss + mode nfft" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -matchedfilter template gauss 0.5 2.0 mode nfft signs both 2 0 \\
        min_separation 1.0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
MatchedFilter_Time_1_0      =   53730.428770000
MatchedFilter_SNR_1_0       = 1006.39329
MatchedFilter_Amplitude_1_0 =    0.0862446
MatchedFilter_Time_2_0      =   53740.360810000
MatchedFilter_SNR_2_0       = 808.77966
MatchedFilter_Amplitude_2_0 =    0.0900151
MatchedFilter_Mean_SNR_0    = -30.16562
MatchedFilter_RMS_SNR_0     = 546.79044

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -matchedfilter template gauss 0.5 2.0 mode nfft signs both 2 0 \
        min_separation 1.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -matchedfilter file template-source mode (2-col ASCII)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -matchedfilter template file" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -matchedfilter template file EXAMPLES/2.mftemplate 2.0 \\
        mode window signs positive 2 0 min_separation 1.0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
MatchedFilter_Time_1_0      =   53730.432890000
MatchedFilter_SNR_1_0       = 1089.20798
MatchedFilter_Amplitude_1_0 =    0.0899192
MatchedFilter_Time_2_0      =   53740.336210000
MatchedFilter_SNR_2_0       = 742.80993
MatchedFilter_Amplitude_2_0 =     0.093375
MatchedFilter_Mean_SNR_0    = 471.45552
MatchedFilter_RMS_SNR_0     = 296.24227

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -matchedfilter template file EXAMPLES/2.mftemplate 2.0 \
        mode window signs positive 2 0 min_separation 1.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -matchedfilter expr template-source mode (analytic expression)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -matchedfilter template expr" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \\
    -matchedfilter template expr "exp(-s*s/0.5)" 2.0 \\
        mode window signs positive 2 0 min_separation 1.0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
MatchedFilter_Time_1_0      =   53730.432890000
MatchedFilter_SNR_1_0       = 1089.23988
MatchedFilter_Amplitude_1_0 =    0.0898513
MatchedFilter_Time_2_0      =   53740.336210000
MatchedFilter_SNR_2_0       = 742.81045
MatchedFilter_Amplitude_2_0 =    0.0932994
MatchedFilter_Mean_SNR_0    = 471.12334
MatchedFilter_RMS_SNR_0     = 296.35869

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -matchedfilter template expr "exp(-s*s/0.5)" 2.0 \
        mode window signs positive 2 0 min_separation 1.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -vonNeumann example 1: unweighted
testnumber=$((testnumber+1))
echo "$testnumber. Testing -vonNeumann unweighted" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline \\
    -vonNeumann
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
VonNeumann_Ratio_0 =   0.02646

EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -vonNeumann \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -vonNeumann example 2: weighted
testnumber=$((testnumber+1))
echo "$testnumber. Testing -vonNeumann weighted" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline \\
    -vonNeumann weighted
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
VonNeumann_Ratio_0 =   0.02019

EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -vonNeumann weighted \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -vonNeumann example 3: weighted + maskpoints (mask out the second half by time)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -vonNeumann weighted + maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline \\
    -expr 'mask=((t-t[0])<30)' \\
    -vonNeumann weighted maskpoints mask
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
VonNeumann_Ratio_1 =   0.02109

EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -expr 'mask=((t-t[0])<30)' \
    -vonNeumann weighted maskpoints mask \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -autcorrelation example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -autocorrelation example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -header \
    -autocorrelation 0.0 10. 0.05 EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
#Name
EXAMPLES/2
EOF

$VARTOOLS -i EXAMPLES/2 -header \
    -autocorrelation 0.0 10. 0.05 EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -binlc example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -binlc example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -header \
    -binlc 1 binsize 0.01 0 \
    -o EXAMPLES/OUTDIR1/2.bin.txt
EOF

cat > $goodout <<EOF
#Name
EXAMPLES/2
EOF

$VARTOOLS -i EXAMPLES/2 -header \
    -binlc 1 binsize 0.01 0 \
    -o EXAMPLES/OUTDIR1/2.bin.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -binlc example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -binlc example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -header \
    -LS 0.1 10. 0.1 1 0 \
    -Phase ls \
    -binlc 1 nbins 100 0 \
    -o EXAMPLES/OUTDIR1/2.phasebin.txt
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308
EOF

$VARTOOLS -i EXAMPLES/2 -header \
    -LS 0.1 10. 0.1 1 0 \
    -Phase ls \
    -binlc 1 nbins 100 0 \
    -o EXAMPLES/OUTDIR1/2.phasebin.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -binlc binshift (new multiplicative formula: t0 -= binshift * binsize)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -binlc binshift" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -binlc average binsize 0.5 binshift 0.5 tcenter -rms -oneline
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/2
Mean_Mag_1     =  10.12069
RMS_1          =   0.03464
Expected_RMS_1 =   0.00046
Npoints_1      =    35

EOF

$VARTOOLS -i EXAMPLES/2 -binlc average binsize 0.5 binshift 0.5 tcenter -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -binlc firstbinshift backward-compat (legacy divisive formula:
# t0 -= firstbinshift / binsize).  Pinned to guard against accidental
# regression of the bug-compat path.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -binlc firstbinshift backward-compat" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -binlc average binsize 0.5 firstbinshift 0.5 tcenter -rms -oneline
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/2
Mean_Mag_1     =  10.11955
RMS_1          =   0.03562
Expected_RMS_1 =   0.00046
Npoints_1      =    36

EOF

$VARTOOLS -i EXAMPLES/2 -binlc average binsize 0.5 firstbinshift 0.5 tcenter -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -BLS example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 20.0 100000 200 0 1 \
        1 EXAMPLES/OUTDIR1/ 1 EXAMPLES/OUTDIR1/ 0 fittrap \
        nobinnedrms ophcurve EXAMPLES/OUTDIR1/ -0.1 1.1 0.001
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3.transit
BLS_Period_1_0               =     2.12319314
BLS_Tc_1_0                   = 53727.297609654204
BLS_SN_1_0                   =   7.21628
BLS_SR_1_0                   =   0.00238
BLS_SDE_1_0                  =   6.31221
BLS_Depth_1_0                =   0.01225
BLS_Qtran_1_0                =   0.04041
BLS_Qingress_1_0             =   0.26351
BLS_OOTmag_1_0               =  10.16692
BLS_i1_1_0                   =   0.98003
BLS_i2_1_0                   =   1.02044
BLS_deltaChi2_1_0            = -24208.38967
BLS_fraconenight_1_0         =   0.42879
BLS_Npointsintransit_1_0     =   180
BLS_Ntransits_1_0            =     4
BLS_Npointsbeforetransit_1_0 =   142
BLS_Npointsaftertransit_1_0  =   163
BLS_Rednoise_1_0             =   0.00148
BLS_Whitenoise_1_0           =   0.00464
BLS_SignaltoPinknoise_1_0    =  14.96273
BLS_Period_invtransit_0      =     1.14590298
BLS_deltaChi2_invtransit_0   = -3262.95028
BLS_MeanMag_0                =  10.16740

EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 20.0 100000 200 0 1 \
        1 EXAMPLES/OUTDIR1/ 1 EXAMPLES/OUTDIR1/ 0 fittrap \
        nobinnedrms ophcurve EXAMPLES/OUTDIR1/ -0.1 1.1 0.001 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -BLS mergepeakdf 1.0 reproduces the default merge resolution (1/T)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS mergepeakdf 1.0 == default" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf 1.0
(output compared against the same -BLS command with no mergepeakdf keyword)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf 1.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -BLS mergepeakdf transit changes the peak selection (finer resolution)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS mergepeakdf transit changes peaks" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf transit 0.5
(expected to differ from the default; finer Df resolves nearby peaks)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf transit 0.5 \
> $testout

if diff $goodout $testout > /dev/null 2>&1 ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
mergepeakdf transit 0.5 did not change the BLS peak selection
EOF
fi

# -BLS mergepeakdf rejects a non-positive factor
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS mergepeakdf bad value errors" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf -1
(expected to exit with an error)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.1 5.0 nf 20000 200 0 3 0 0 0 mergepeakdf -1 \
> $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
mergepeakdf with a non-positive factor should have failed but exited 0
EOF
fi

# -BLS extraparams with more peaks requested than exist: the unfilled peaks
# must report -1 for their extra-parameter columns, not garbage read through
# an uninitialized best_id index (regression: when foundsofar < Npeak the
# fill-in loop left best_id[] unset, so GetExtraBLSParameters1 indexed
# probvals[] with a stale value -> wrong LogProb/PeakArea/SRShift/... and, for
# a sufficiently out-of-range index, a segfault).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS extraparams unfilled-peak sentinels" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline
    -BLS q 0.01 0.1 0.5 2.0 500 100 0 30 0 0 0 extraparams nobinnedrms
(only a few distinct peaks exist over this range; peaks beyond that must
 report -1 for the extra-parameter columns rather than uninitialized garbage)
EOF

cat > $goodout <<EOF
BLS_SRShift_5_0                     = -1
BLS_SRSig_5_0                       = -1
BLS_SRShiftSNR_5_0                  = -1
BLS_FreqLow_5_0                     = -1
BLS_FreqHigh_5_0                    = -1
BLS_LogProb_5_0                     = -1
BLS_PeakArea_5_0                    = -1
BLS_PeakMean_5_0                    = -1
BLS_PeakDev_5_0                     = -1
BLS_SRShift_30_0                    = -1
BLS_SRSig_30_0                      = -1
BLS_SRShiftSNR_30_0                 = -1
BLS_FreqLow_30_0                    = -1
BLS_FreqHigh_30_0                   = -1
BLS_LogProb_30_0                    = -1
BLS_PeakArea_30_0                   = -1
BLS_PeakMean_30_0                   = -1
BLS_PeakDev_30_0                    = -1
EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -BLS q 0.01 0.1 0.5 2.0 500 100 0 30 0 0 0 extraparams nobinnedrms 2>/dev/null \
    | grep -E 'BLS_(LogProb|FreqLow|FreqHigh|PeakArea|PeakMean|PeakDev|SRShift|SRSig|SRShiftSNR)_(5|30)_0 ' \
> $testout

lastcode=${PIPESTATUS[0]}

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -BLSFixDurTc mergepeakdf 1.0 reproduces the default merge resolution
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLSFixDurTc mergepeakdf 1.0 == default" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLSFixDurTc duration fix 0.08 Tc fix 53727.3 0.5 5.0 5000 0 3 0 0 0 mergepeakdf 1.0
(output compared against the same command with no mergepeakdf keyword)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLSFixDurTc duration fix 0.08 Tc fix 53727.3 0.5 5.0 5000 0 3 0 0 0 \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLSFixDurTc duration fix 0.08 Tc fix 53727.3 0.5 5.0 5000 0 3 0 0 0 mergepeakdf 1.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -BLS medsn: BLS_SN reports the median-filter S/N, BLS_SR the raw residue
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS medsn output" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn
(BLS_SN is the median-filter S/N; BLS_SR is the raw signal residue)
EOF

cat > $goodout <<EOF
BLS_Period_1_0               =     2.12312625
BLS_SN_1_0                   =   6.16362
BLS_SR_1_0                   =   0.00237
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn 2>/dev/null \
    | grep -E 'BLS_(Period|SN|SR)_1_0 ' \
> $testout

lastcode=${PIPESTATUS[0]}
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -BLS medsn fixedsteps: on a uniform (nf) frequency grid the fixed-bin-count
# window and the fixed-frequency-range window cover the same centred set of bins
# -- and hence give byte-identical BLS_SN -- WHEN floor(medwindow/df) is odd (so
# the odd-forcing in fixedsteps leaves the count unchanged).  For these fixed
# parameters (nf 20000, f in [0.2,2.0] c/d, medwindow 0.5) floor(medwindow/df) is
# odd, so the two modes coincide exactly; this is a deterministic property of
# THESE parameters, not a general guarantee (if floor(medwindow/df) were even
# =2m, the frequency-range window would span 2m+1 bins while fixedsteps forces it
# down to the nearest odd 2m-1, a two-bin difference).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS medsn fixedsteps (uniform grid == frequency range)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn medwindow 0.5 [fixedsteps]
(on a uniform-frequency grid fixedsteps must reproduce the frequency-range medsn S/N)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn medwindow 0.5 2>/dev/null \
    | grep -E 'BLS_(Period|SN)_[1-3]_0 ' \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn medwindow 0.5 fixedsteps 2>/dev/null \
    | grep -E 'BLS_(Period|SN)_[1-3]_0 ' \
> $testout

CompareOutput $testnumber $testc $testout $goodout

# -BLS medsn leaves BLS_Period and BLS_SR unchanged from a standard run
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS medsn leaves SR unchanged" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 [medsn]
(Period and SR columns must be identical with and without medsn)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 2>/dev/null \
    | grep -E 'BLS_(Period|SR)_[1-3]_0 ' \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn 2>/dev/null \
    | grep -E 'BLS_(Period|SR)_[1-3]_0 ' \
> $testout

CompareOutput $testnumber $testc $testout $goodout

# -BLS medsn useforpeaks changes the peak selection
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS medsn useforpeaks changes peaks" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn [useforpeaks]
(useforpeaks selects peaks by the median-filter S/N; periods should differ)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn 2>/dev/null \
    | grep -E 'BLS_Period_[1-3]_0 ' \
> $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 20000 200 0 3 0 0 0 medsn useforpeaks 2>/dev/null \
    | grep -E 'BLS_Period_[1-3]_0 ' \
> $testout

if diff $goodout $testout > /dev/null 2>&1 ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
medsn useforpeaks did not change the BLS peak selection
EOF
fi

# -BLSFixDurTc medsn: BLSFixDurTc_SN reports the median-filter S/N
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLSFixDurTc medsn output" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLSFixDurTc duration fix 0.08 Tc fix 53727.3 0.5 5.0 5000 0 3 0 0 0 medsn
(BLSFixDurTc_SN is the median-filter S/N; BLSFixDurTc_SR the raw residue)
EOF

cat > $goodout <<EOF
BLSFixDurTc_SN_1_0                   =   5.84023
BLSFixDurTc_SR_1_0                   =   0.00229
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLSFixDurTc duration fix 0.08 Tc fix 53727.3 0.5 5.0 5000 0 3 0 0 0 medsn 2>/dev/null \
    | grep -E 'BLSFixDurTc_(SN|SR)_1_0 ' \
> $testout

lastcode=${PIPESTATUS[0]}
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -BLS medsn useforpeaks: the periodogram SR column is still the raw SR.
# Regression for the bug where p[] (overwritten by the medsn spectrum to rank
# peaks) was used to reconstruct the SR column, corrupting it.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS medsn useforpeaks periodogram SR unchanged" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline
    -BLS q 0.01 0.1 0.5 5.0 nf 5000 200 0 3 1 EXAMPLES/OUTDIR1/ 0 0 [medsn useforpeaks]
(the SR column of the output .bls periodogram must match a standard run)
EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 5000 200 0 3 1 EXAMPLES/OUTDIR1/ 0 0 2>/dev/null >/dev/null
gawk 'NR>1{print $3}' EXAMPLES/OUTDIR1/3.transit.bls > $goodout

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -BLS q 0.01 0.1 0.5 5.0 nf 5000 200 0 3 1 EXAMPLES/OUTDIR1/ 0 0 medsn useforpeaks 2>/dev/null >/dev/null
gawk 'NR>1{print $3}' EXAMPLES/OUTDIR1/3.transit.bls > $testout

CompareOutput $testnumber $testc $testout $goodout


# -BLSFixPer example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLSFixPer example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -ascii -oneline \
    -rms \
    -BLSFixPer fix 2.12345 q 0.01 0.1 200 0 0 1 fittrap \
    -rms
EOF

cat > $goodout <<EOF
Name                             = EXAMPLES/3.transit
Mean_Mag_0                       =  10.16727
RMS_0                            =   0.00542
Expected_RMS_0                   =   0.00104
Npoints_0                        =  3417
BLSFixPer_Period_1               =     2.12345000
BLSFixPer_Tc_1                   = 53727.29676321477
BLSFixPer_SR_1                   =   0.00238
BLSFixPer_Depth_1                =   0.01189
BLSFixPer_Qtran_1                =   0.03626
BLSFixPer_Qingress_1             =   0.20623
BLSFixPer_OOTmag_1               =  10.16687
BLSFixPer_i1_1                   =   0.98158
BLSFixPer_i2_1                   =   1.01785
BLSFixPer_deltaChi2_1            = -24228.56603
BLSFixPer_fraconenight_1         =   0.43055
BLSFixPer_Npointsintransit_1     =   166
BLSFixPer_Ntransits_1            =     4
BLSFixPer_Npointsbeforetransit_1 =   129
BLSFixPer_Npointsaftertransit_1  =   144
BLSFixPer_Rednoise_1             =   0.00152
BLSFixPer_Whitenoise_1           =   0.00464
BLSFixPer_SignaltoPinknoise_1    =  14.13959
BLSFixPer_deltaChi2_invtransit_1 = -2934.30109
BLSFixPer_MeanMag_1              =  10.16740
Mean_Mag_2                       =  10.16678
RMS_2                            =   0.00489
Expected_RMS_2                   =   0.00104
Npoints_2                        =  3417

EOF

$VARTOOLS -i EXAMPLES/3.transit -ascii -oneline \
    -rms \
    -BLSFixPer fix 2.12345 q 0.01 0.1 200 0 0 1 fittrap \
    -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -changeerror example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -changeerror example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/4 -ascii -oneline \
    -chi2 \
    -changeerror \
    -chi2
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/4
Chi2_0              =      5.19874
Weighted_Mean_Mag_0 =  10.35137
Mean_Mag_1          =  10.35142
RMS_1               =   0.00209
Npoints_1           =  3227
Chi2_2              =      1.00031
Weighted_Mean_Mag_2 =  10.35142

EOF

$VARTOOLS -i EXAMPLES/4 -ascii -oneline \
    -chi2 \
    -changeerror \
    -chi2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -changevariable example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -changevariable example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list \
    -LS 0.1 100.0 0.1 1 0 \
    -expr 'phase=t' \
    -changevariable t phase \
    -Phase ls \
    -changevariable t t \
    -o EXAMPLES/OUTDIR1 nameformat "%s.phase.txt" \
        columnformat "t:%17.9f,mag:%9.5f,err:%9.5f,phase:%9.5f" \
    -header
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0
EXAMPLES/1    77.76775250 -5710.91013    0.99392   38.81513
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308
EXAMPLES/3    18.29829471  -26.09202    0.03822   11.87999
EXAMPLES/4     0.99383709  -90.59677    0.12488   11.63276
EXAMPLES/5     7.06979568  -86.82830    0.10042   11.03518
EXAMPLES/6    22.21935786  -59.44675    0.07034    9.96198
EXAMPLES/7     0.14747089  -12.56404    0.01933    4.85468
EXAMPLES/8     0.93696087  -79.26500    0.09115    9.35161
EXAMPLES/9     7.06979568  -48.29326    0.05781   11.13720
EXAMPLES/10     0.96906857  -52.91818    0.06257    9.66926
EOF

$VARTOOLS -l EXAMPLES/lc_list \
    -LS 0.1 100.0 0.1 1 0 \
    -expr 'phase=t' \
    -changevariable t phase \
    -Phase ls \
    -changevariable t t \
    -o EXAMPLES/OUTDIR1 nameformat "%s.phase.txt" \
        columnformat "t:%17.9f,mag:%9.5f,err:%9.5f,phase:%9.5f" \
    -header \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -chi2 example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -chi2 example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -header -l EXAMPLES/lc_list -chi2
EOF

cat > $goodout <<EOF
#Name Chi2_0 Weighted_Mean_Mag_0
EXAMPLES/1  34711.71793  10.24430
EXAMPLES/2   1709.50065  10.11178
EXAMPLES/3     27.06322  10.16684
EXAMPLES/4      5.19874  10.35137
EXAMPLES/5      8.26418  10.43932
EXAMPLES/6      3.94650  10.52748
EXAMPLES/7     10.39941  10.56951
EXAMPLES/8      4.19887  10.61132
EXAMPLES/9      2.67020  10.73129
EXAMPLES/10      3.72218  10.87763
EOF

$VARTOOLS -header -l EXAMPLES/lc_list -chi2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -chi2bin example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -chi2bin example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -header -l EXAMPLES/lc_list \
    -chi2bin 5 5.0 10.0 60.0 1440 14400
EOF

cat > $goodout <<EOF
#Name Chi2Bin_5.0_0 Weight_Mean_Mag_Bin_5.0_0 Chi2Bin_10.0_0 Weight_Mean_Mag_Bin_10.0_0 Chi2Bin_60.0_0 Weight_Mean_Mag_Bin_60.0_0 Chi2Bin_1440.0_0 Weight_Mean_Mag_Bin_1440.0_0 Chi2Bin_14400.0_0 Weight_Mean_Mag_Bin_14400.0_0
EXAMPLES/1 228254.48109  10.23970 405745.83067  10.23903 1619850.72683  10.23607 6446329.92664  10.20336 14569840.53581  10.20009
EXAMPLES/2  10710.26878  10.10721  19525.73651  10.10720  82101.02128  10.10680 172928.13393  10.10747  15967.17229  10.11131
EXAMPLES/3     49.89202  10.16683     65.41749  10.16684    151.04489  10.16681    297.75291  10.16657    395.88712  10.16666
EXAMPLES/4     15.04175  10.35126     23.17347  10.35126     74.10398  10.35130    247.44014  10.35135    164.13887  10.35133
EXAMPLES/5     23.59164  10.43913     37.11690  10.43911    128.16520  10.43912    350.68371  10.43902    402.40959  10.43918
EXAMPLES/6     10.03222  10.52737     15.47193  10.52737     41.62336  10.52735     78.01005  10.52738     75.62758  10.52748
EXAMPLES/7     21.01770  10.56942     28.78196  10.56942     55.11081  10.56944     37.05850  10.56945     10.66248  10.56953
EXAMPLES/8     11.74891  10.61119     19.46837  10.61119     75.72787  10.61118    235.99781  10.61118     89.56209  10.61117
EXAMPLES/9      5.60637  10.73120      7.84047  10.73120     22.83600  10.73119     54.28169  10.73115     42.56913  10.73126
EXAMPLES/10      8.95585  10.87751     13.58515  10.87751     36.27533  10.87748     73.19929  10.87747     82.72547  10.87762
EOF

$VARTOOLS -header -l EXAMPLES/lc_list \
    -chi2bin 5 5.0 10.0 60.0 1440 14400 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -clip example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -clip example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -oneline -i EXAMPLES/5 \
    -rms \
    -clip 3. 1 \
    -rms \
    -o EXAMPLES/OUTDIR1/5.clip.txt
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/5
Mean_Mag_0     =  10.43962
RMS_0          =   0.00288
Expected_RMS_0 =   0.00114
Npoints_0      =  3903
Nclip_1        =    52
Mean_Mag_2     =  10.43960
RMS_2          =   0.00266
Expected_RMS_2 =   0.00114
Npoints_2      =  3851

EOF

$VARTOOLS -oneline -i EXAMPLES/5 \
    -rms \
    -clip 3. 1 \
    -rms \
    -o EXAMPLES/OUTDIR1/5.clip.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -converttime example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -converttime example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 -quiet \
    -converttime input jd inputsubtract 2400000. \
        output hjd outputsubtract 2400000. \
        radec fix 88.079166 32.5533 \
    -o EXAMPLES/OUTDIR1/1.hjdutc
EOF

cat > $goodout <<EOF
EOF

$VARTOOLS -i EXAMPLES/1 -quiet \
    -converttime input jd inputsubtract 2400000. \
        output hjd outputsubtract 2400000. \
        radec fix 88.079166 32.5533 \
    -o EXAMPLES/OUTDIR1/1.hjdutc \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -converttime example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -converttime example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1.UTC -quiet \
    -readformat 0 inpututc '%Y-%M-%DT%h:%m:%s' 1 2 3 \
    -converttime input jd inputsys-utc \
        output bjd outputsubtract 2400000. outputsys-tdb \
        radec fix 88.079166 32.5533 \
        ephemfile $CSPICE_EPHEM_FILE \
        leapsecfile $CSPICE_LEAPSEC_FILE \
        planetdatafile $CSPICE_PLANETDATA_FILE \
        observatory flwo \
    -o EXAMPLES/OUTDIR1/1.bjdtdb
EOF

cat > $goodout <<EOF
EOF

$VARTOOLS -i EXAMPLES/1.UTC -quiet \
    -readformat 0 inpututc '%Y-%M-%DT%h:%m:%s' 1 2 3 \
    -converttime input jd inputsys-utc \
        output bjd outputsubtract 2400000. outputsys-tdb \
        radec fix 88.079166 32.5533 \
        ephemfile $CSPICE_EPHEM_FILE \
        leapsecfile $CSPICE_LEAPSEC_FILE \
        planetdatafile $CSPICE_PLANETDATA_FILE \
        observatory flwo \
    -o EXAMPLES/OUTDIR1/1.bjdtdb \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -copylc example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -copylc example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -LS 0.1 10. 0.1 1 0 \
    -copylc 100 \
    -expr 'mag=err*gauss()' \
    -LS 0.1 10. 0.1 1 0 \
    -header
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0 LS_Period_1_3 Log10_LS_Prob_1_3 LS_Periodogram_Value_1_3 LS_SNR_1_3
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308     1.30155234   -0.27586    0.00405    5.65274
EXAMPLES/2_copy1.1     1.23440877 -4000.59209    0.99619   45.98308     0.33922684   -0.11086    0.00364    6.04487
EXAMPLES/2_copy1.2     1.23440877 -4000.59209    0.99619   45.98308     0.29541406   -0.00000    0.00196    4.46575
EXAMPLES/2_copy1.3     1.23440877 -4000.59209    0.99619   45.98308     0.31263418   -0.02265    0.00322    5.20972
EXAMPLES/2_copy1.4     1.23440877 -4000.59209    0.99619   45.98308     0.10555514   -0.72736    0.00483    6.67175
EXAMPLES/2_copy1.5     1.23440877 -4000.59209    0.99619   45.98308     1.16943989   -0.17087    0.00381    5.69068
EXAMPLES/2_copy1.6     1.23440877 -4000.59209    0.99619   45.98308     0.10526938   -0.00119    0.00281    5.85720
EXAMPLES/2_copy1.7     1.23440877 -4000.59209    0.99619   45.98308     0.43628473   -0.02488    0.00324    4.83923
EXAMPLES/2_copy1.8     1.23440877 -4000.59209    0.99619   45.98308     0.22298997   -0.39686    0.00428    5.71502
EXAMPLES/2_copy1.9     1.23440877 -4000.59209    0.99619   45.98308     0.60637624   -0.63588    0.00468    8.30357
EXAMPLES/2_copy1.10     1.23440877 -4000.59209    0.99619   45.98308     0.42906346   -0.00226    0.00288    4.61452
EXAMPLES/2_copy1.11     1.23440877 -4000.59209    0.99619   45.98308     0.79557803   -0.28802    0.00407    5.84913
EXAMPLES/2_copy1.12     1.23440877 -4000.59209    0.99619   45.98308     0.10880413   -0.13341    0.00371    6.01680
EXAMPLES/2_copy1.13     1.23440877 -4000.59209    0.99619   45.98308     0.11377872   -0.00180    0.00286    4.32774
EXAMPLES/2_copy1.14     1.23440877 -4000.59209    0.99619   45.98308     2.33887977   -0.00074    0.00277    4.31805
EXAMPLES/2_copy1.15     1.23440877 -4000.59209    0.99619   45.98308     0.13070211   -0.10909    0.00363    5.23612
EXAMPLES/2_copy1.16     1.23440877 -4000.59209    0.99619   45.98308     0.12467776   -1.49602    0.00594    8.11634
EXAMPLES/2_copy1.17     1.23440877 -4000.59209    0.99619   45.98308     0.31421314   -3.30096    0.00844   12.07729
EXAMPLES/2_copy1.18     1.23440877 -4000.59209    0.99619   45.98308     0.30527086   -1.00245    0.00524    5.33263
EXAMPLES/2_copy1.19     1.23440877 -4000.59209    0.99619   45.98308     1.08766087   -1.27288    0.00563    5.84371
EXAMPLES/2_copy1.20     1.23440877 -4000.59209    0.99619   45.98308     2.65872658   -1.56740    0.00604   12.00997
EXAMPLES/2_copy1.21     1.23440877 -4000.59209    0.99619   45.98308     0.14919473   -0.01698    0.00317    4.77122
EXAMPLES/2_copy1.22     1.23440877 -4000.59209    0.99619   45.98308     0.10473771   -0.56756    0.00457    6.91490
EXAMPLES/2_copy1.23     1.23440877 -4000.59209    0.99619   45.98308     0.15308613   -2.08825    0.00677    8.82486
EXAMPLES/2_copy1.24     1.23440877 -4000.59209    0.99619   45.98308     0.15286045   -0.21157    0.00391    5.29428
EXAMPLES/2_copy1.25     1.23440877 -4000.59209    0.99619   45.98308     0.10431623   -0.51571    0.00449    6.89875
EXAMPLES/2_copy1.26     1.23440877 -4000.59209    0.99619   45.98308     0.23371225   -0.36089    0.00422    4.63263
EXAMPLES/2_copy1.27     1.23440877 -4000.59209    0.99619   45.98308     0.19249444   -0.03989    0.00335    4.82121
EXAMPLES/2_copy1.28     1.23440877 -4000.59209    0.99619   45.98308     0.46016422   -0.02513    0.00324    4.95631
EXAMPLES/2_copy1.29     1.23440877 -4000.59209    0.99619   45.98308     0.10235966   -0.18527    0.00385    5.54652
EXAMPLES/2_copy1.30     1.23440877 -4000.59209    0.99619   45.98308     0.13819236   -0.02953    0.00328    4.84721
EXAMPLES/2_copy1.31     1.23440877 -4000.59209    0.99619   45.98308     0.15631709   -0.00075    0.00277    5.59295
EXAMPLES/2_copy1.32     1.23440877 -4000.59209    0.99619   45.98308     2.00690974   -1.77429    0.00633    9.51435
EXAMPLES/2_copy1.33     1.23440877 -4000.59209    0.99619   45.98308     0.12358801   -0.00396    0.00295    5.60542
EXAMPLES/2_copy1.34     1.23440877 -4000.59209    0.99619   45.98308     0.15742460   -0.01580    0.00316    5.10675
EXAMPLES/2_copy1.35     1.23440877 -4000.59209    0.99619   45.98308     0.19978870   -0.00009    0.00260    4.08781
EXAMPLES/2_copy1.36     1.23440877 -4000.59209    0.99619   45.98308     0.57819890   -0.01744    0.00317    6.18595
EXAMPLES/2_copy1.37     1.23440877 -4000.59209    0.99619   45.98308     1.51741956   -0.00726    0.00303    4.92978
EXAMPLES/2_copy1.38     1.23440877 -4000.59209    0.99619   45.98308     0.15107868   -0.13744    0.00372    5.12093
EXAMPLES/2_copy1.39     1.23440877 -4000.59209    0.99619   45.98308     0.13589821   -0.02081    0.00321    5.73873
EXAMPLES/2_copy1.40     1.23440877 -4000.59209    0.99619   45.98308     2.01994162   -0.40871    0.00430    5.08717
EXAMPLES/2_copy1.41     1.23440877 -4000.59209    0.99619   45.98308     0.34296693   -0.00925    0.00307    6.00696
EXAMPLES/2_copy1.42     1.23440877 -4000.59209    0.99619   45.98308     0.11242176   -0.38220    0.00426    5.66921
EXAMPLES/2_copy1.43     1.23440877 -4000.59209    0.99619   45.98308     0.15663193   -0.03027    0.00328    5.71402
EXAMPLES/2_copy1.44     1.23440877 -4000.59209    0.99619   45.98308     0.29682348   -0.06002    0.00345    7.19634
EXAMPLES/2_copy1.45     1.23440877 -4000.59209    0.99619   45.98308     0.10307191   -0.50396    0.00447    6.66329
EXAMPLES/2_copy1.46     1.23440877 -4000.59209    0.99619   45.98308     0.28749631   -0.01008    0.00308    4.58968
EXAMPLES/2_copy1.47     1.23440877 -4000.59209    0.99619   45.98308     0.47783565   -0.21388    0.00391    4.57496
EXAMPLES/2_copy1.48     1.23440877 -4000.59209    0.99619   45.98308     0.18615859   -0.18509    0.00385    4.24486
EXAMPLES/2_copy1.49     1.23440877 -4000.59209    0.99619   45.98308     1.09147723   -0.03929    0.00334    4.78926
EXAMPLES/2_copy1.50     1.23440877 -4000.59209    0.99619   45.98308     3.07991099   -0.30066    0.00410    7.02316
EXAMPLES/2_copy1.51     1.23440877 -4000.59209    0.99619   45.98308     0.82293918   -1.26071    0.00561    8.58879
EXAMPLES/2_copy1.52     1.23440877 -4000.59209    0.99619   45.98308     0.34679042   -0.51171    0.00448    6.79062
EXAMPLES/2_copy1.53     1.23440877 -4000.59209    0.99619   45.98308     0.13619571   -0.04056    0.00335    6.91699
EXAMPLES/2_copy1.54     1.23440877 -4000.59209    0.99619   45.98308     0.21438388   -0.81053    0.00495    5.47653
EXAMPLES/2_copy1.55     1.23440877 -4000.59209    0.99619   45.98308     0.19588855   -1.67512    0.00619   10.19914
EXAMPLES/2_copy1.56     1.23440877 -4000.59209    0.99619   45.98308     0.42438064   -1.17493    0.00549   10.12036
EXAMPLES/2_copy1.57     1.23440877 -4000.59209    0.99619   45.98308     0.44887592   -0.20760    0.00390    6.38369
EXAMPLES/2_copy1.58     1.23440877 -4000.59209    0.99619   45.98308     0.57605743   -0.97678    0.00520    7.56130
EXAMPLES/2_copy1.59     1.23440877 -4000.59209    0.99619   45.98308     0.25539492   -0.76212    0.00488    8.07138
EXAMPLES/2_copy1.60     1.23440877 -4000.59209    0.99619   45.98308     0.37614391   -0.01746    0.00317    4.81228
EXAMPLES/2_copy1.61     1.23440877 -4000.59209    0.99619   45.98308     0.16226970   -0.04374    0.00337    5.64005
EXAMPLES/2_copy1.62     1.23440877 -4000.59209    0.99619   45.98308     0.19166421   -0.19546    0.00387    5.49266
EXAMPLES/2_copy1.63     1.23440877 -4000.59209    0.99619   45.98308     0.14056530   -0.02250    0.00322    4.62794
EXAMPLES/2_copy1.64     1.23440877 -4000.59209    0.99619   45.98308     0.12089818   -0.14223    0.00373    4.70295
EXAMPLES/2_copy1.65     1.23440877 -4000.59209    0.99619   45.98308     0.10135908   -0.00480    0.00297    5.33695
EXAMPLES/2_copy1.66     1.23440877 -4000.59209    0.99619   45.98308     0.35348978   -0.00124    0.00282    4.20429
EXAMPLES/2_copy1.67     1.23440877 -4000.59209    0.99619   45.98308     0.10537636   -0.45705    0.00439    6.02637
EXAMPLES/2_copy1.68     1.23440877 -4000.59209    0.99619   45.98308     0.22789085   -0.32197    0.00414    5.55893
EXAMPLES/2_copy1.69     1.23440877 -4000.59209    0.99619   45.98308     0.23946960   -0.06220    0.00346    5.71592
EXAMPLES/2_copy1.70     1.23440877 -4000.59209    0.99619   45.98308     0.66044800   -0.02767    0.00326    5.67690
EXAMPLES/2_copy1.71     1.23440877 -4000.59209    0.99619   45.98308     0.10649470   -0.01080    0.00309    4.60399
EXAMPLES/2_copy1.72     1.23440877 -4000.59209    0.99619   45.98308     0.64403936   -0.56662    0.00457    5.77561
EXAMPLES/2_copy1.73     1.23440877 -4000.59209    0.99619   45.98308     0.13186563   -0.20002    0.00388    6.11299
EXAMPLES/2_copy1.74     1.23440877 -4000.59209    0.99619   45.98308     0.13691506   -0.00052    0.00273    5.44508
EXAMPLES/2_copy1.75     1.23440877 -4000.59209    0.99619   45.98308     0.10526938   -0.15978    0.00378    5.32760
EXAMPLES/2_copy1.76     1.23440877 -4000.59209    0.99619   45.98308     0.14031169   -0.48672    0.00444    5.80922
EXAMPLES/2_copy1.77     1.23440877 -4000.59209    0.99619   45.98308     3.38120663   -0.20783    0.00390    7.26696
EXAMPLES/2_copy1.78     1.23440877 -4000.59209    0.99619   45.98308     0.22379209   -0.24263    0.00398    5.27832
EXAMPLES/2_copy1.79     1.23440877 -4000.59209    0.99619   45.98308     0.10362126   -0.16216    0.00379    5.93410
EXAMPLES/2_copy1.80     1.23440877 -4000.59209    0.99619   45.98308     0.10219153   -0.07625    0.00352    6.19129
EXAMPLES/2_copy1.81     1.23440877 -4000.59209    0.99619   45.98308     0.10119421   -0.87677    0.00505    9.38442
EXAMPLES/2_copy1.82     1.23440877 -4000.59209    0.99619   45.98308     0.33127903   -0.32275    0.00414    5.30451
EXAMPLES/2_copy1.83     1.23440877 -4000.59209    0.99619   45.98308     1.40122077   -0.07351    0.00351    5.52852
EXAMPLES/2_copy1.84     1.23440877 -4000.59209    0.99619   45.98308     0.79761797   -0.00000    0.00229    4.78307
EXAMPLES/2_copy1.85     1.23440877 -4000.59209    0.99619   45.98308     0.12198863   -0.08352    0.00355    5.63235
EXAMPLES/2_copy1.86     1.23440877 -4000.59209    0.99619   45.98308     0.45948451   -0.11837    0.00366    4.86883
EXAMPLES/2_copy1.87     1.23440877 -4000.59209    0.99619   45.98308     0.17765335   -1.06828    0.00533    6.87710
EXAMPLES/2_copy1.88     1.23440877 -4000.59209    0.99619   45.98308     0.11978090   -0.04885    0.00339    5.02613
EXAMPLES/2_copy1.89     1.23440877 -4000.59209    0.99619   45.98308     0.11598472   -0.00108    0.00280    4.44741
EXAMPLES/2_copy1.90     1.23440877 -4000.59209    0.99619   45.98308     0.13800843   -0.10738    0.00363    4.64128
EXAMPLES/2_copy1.91     1.23440877 -4000.59209    0.99619   45.98308     0.35591649   -0.00001    0.00247    4.31954
EXAMPLES/2_copy1.92     1.23440877 -4000.59209    0.99619   45.98308     0.21768440   -0.12485    0.00368    6.08624
EXAMPLES/2_copy1.93     1.23440877 -4000.59209    0.99619   45.98308     0.10573454   -0.36367    0.00422    5.94058
EXAMPLES/2_copy1.94     1.23440877 -4000.59209    0.99619   45.98308     0.34912571   -0.15915    0.00378    5.31854
EXAMPLES/2_copy1.95     1.23440877 -4000.59209    0.99619   45.98308     0.57287479   -1.31290    0.00568    7.33831
EXAMPLES/2_copy1.96     1.23440877 -4000.59209    0.99619   45.98308     0.36813137   -0.94701    0.00516    6.39972
EXAMPLES/2_copy1.97     1.23440877 -4000.59209    0.99619   45.98308     0.15919704   -0.33958    0.00418    5.20312
EXAMPLES/2_copy1.98     1.23440877 -4000.59209    0.99619   45.98308     0.16432700   -0.36919    0.00423    6.12480
EXAMPLES/2_copy1.99     1.23440877 -4000.59209    0.99619   45.98308     0.28564831   -0.45396    0.00438    6.51046
EXAMPLES/2_copy1.100     1.23440877 -4000.59209    0.99619   45.98308     0.27407137   -0.00087    0.00278    6.17280
EOF

$VARTOOLS -i EXAMPLES/2 -LS 0.1 10. 0.1 1 0 \
    -copylc 100 \
    -expr 'mag=err*gauss()' \
    -LS 0.1 10. 0.1 1 0 \
    -header \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -decorr example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -decorr example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -rms \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms
EOF

cat > $goodout <<EOF
#Name Mean_Mag_0 RMS_0 Expected_RMS_0 Npoints_0 Decorr_constant_term_1 Decorr_constant_term_err_1 LCColumn_1_coeff_1_1 LCColumn_1_coeff_err_1_1 LCColumn_1_coeff_2_1 LCColumn_1_coeff_err_2_1 Decorr_chi2_1 Mean_Mag_2 RMS_2 Expected_RMS_2 Npoints_2
EXAMPLES/1  10.24745   0.15944   0.00101  3122     10.0830375984825      0.0000325849746      0.0097933162509      0.0000059117875      0.0002554062775      0.0000001956124      6.68601  10.24728   0.00211   0.00101  3122
EXAMPLES/2  10.11802   0.03663   0.00102  3313     10.1089753109696      0.0000321843725      0.0003489758977      0.0000058446481     -0.0000050541834      0.0000001932089   1755.64028  10.12417   0.03657   0.00102  3313
EXAMPLES/3  10.16674   0.00490   0.00104  3417     10.1659431955329      0.0000324178381      0.0000836121707      0.0000059111825     -0.0000001270601      0.0000001955122     26.40822  10.16662   0.00485   0.00104  3417
EXAMPLES/4  10.35142   0.00209   0.00114  3227     10.3504285453973      0.0000364204458      0.0001938021136      0.0000065445962     -0.0000058852944      0.0000002184623      4.92236  10.35144   0.00205   0.00114  3227
EXAMPLES/5  10.43962   0.00288   0.00114  3903     10.4381409961476      0.0000333590373      0.0001754549866      0.0000061441544     -0.0000036936281      0.0000002040797      7.82090  10.43987   0.00285   0.00114  3903
EXAMPLES/6  10.52762   0.00209   0.00121  3933     10.5268081102353      0.0000351765599      0.0001431023590      0.0000064831117     -0.0000043442275      0.0000002152375      3.83110  10.52772   0.00206   0.00121  3933
EXAMPLES/7  10.56966   0.00349   0.00116  3626     10.5695886705431      0.0000361386139      0.0000047832341      0.0000067249822     -0.0000006353454      0.0000002256379     10.40848  10.56981   0.00348   0.00116  3626
EXAMPLES/8  10.61152   0.00225   0.00125  3957     10.6116126344903      0.0000363856952     -0.0001259754440      0.0000067138507      0.0000051862416      0.0000002229581      4.06144  10.61174   0.00221   0.00125  3957
EXAMPLES/9  10.73139   0.00187   0.00133  3954     10.7308002296744      0.0000386306851      0.0000885383168      0.0000071460623     -0.0000023248367      0.0000002373138      2.62157  10.73147   0.00186   0.00133  3954
EXAMPLES/10  10.87781   0.00236   0.00143  3974     10.8767761937821      0.0000414614974      0.0001687838294      0.0000076663594     -0.0000048171315      0.0000002542888      3.59696  10.87794   0.00233   0.00143  3974
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -rms \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -dftclean example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -dftclean example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \
    -dftclean 4 maxfreq 10. outdspec EXAMPLES/OUTDIR1 \
        finddirtypeaks 1 clip 5. 1
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/2
DFTCLEAN_DSPEC_PEAK_FREQ_0_0 =     0.81189711
DFTCLEAN_DSPEC_PEAK_POW_0_0  = 0.000687634
DFTCLEAN_DSPEC_PEAK_SNR_0_0  =   59.8532

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -dftclean 4 maxfreq 10. outdspec EXAMPLES/OUTDIR1 \
        finddirtypeaks 1 clip 5. 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -dftclean example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -dftclean example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/4 -oneline -ascii \
    -Injectharm fix 0.697516 0 ampfix 0.1 phaserand 0 0 \
    -Injectharm fix 2.123456 0 ampfix 0.05 phaserand 0 0 \
    -Injectharm fix 0.426515 0 ampfix 0.01 phaserand 0 0 \
    -dftclean 4 maxfreq 10. outdspec EXAMPLES/OUTDIR1 \
        finddirtypeaks 3 clip 5. 1 \
        outwfunc EXAMPLES/OUTDIR1 \
        clean 0.5 5.0 outcbeam EXAMPLES/OUTDIR1 \
        outcspec EXAMPLES/OUTDIR1 \
        findcleanpeaks 3 clip 5. 1 \
        verboseout
EOF

cat > $goodout <<EOF
Name                            = EXAMPLES/4
Injectharm_Period_0             =     0.69751600
Injectharm_Fundamental_Amp_0    =   0.10000
Injectharm_Fundamental_Phase_0  =   0.84019
Injectharm_Period_1             =     2.12345600
Injectharm_Fundamental_Amp_1    =   0.05000
Injectharm_Fundamental_Phase_1  =   0.39438
Injectharm_Period_2             =     0.42651500
Injectharm_Fundamental_Amp_2    =   0.01000
Injectharm_Fundamental_Phase_2  =   0.78310
DFTCLEAN_DSPEC_PEAK_FREQ_0_3    =     1.43890675
DFTCLEAN_DSPEC_PEAK_POW_0_3     = 0.0033349
DFTCLEAN_DSPEC_PEAK_SNR_0_3     =    67.932
DFTCLEAN_DSPEC_PEAK_FREQ_1_3    =     0.43408360
DFTCLEAN_DSPEC_PEAK_POW_1_3     = 0.00294915
DFTCLEAN_DSPEC_PEAK_SNR_1_3     =   59.9866
DFTCLEAN_DSPEC_PEAK_FREQ_2_3    =     2.43569132
DFTCLEAN_DSPEC_PEAK_POW_2_3     = 0.00209661
DFTCLEAN_DSPEC_PEAK_SNR_2_3     =   42.4262
DFTCLEAN_DSPEC_AVESPEC_3        = 3.68371e-05
DFTCLEAN_DSPEC_STDSPEC_3        = 4.85494e-05
DFTCLEAN_DSPEC_AVESPEC_NOCLIP_3 = 8.70341e-05
DFTCLEAN_DSPEC_STDSPEC_NOCLIP_3 = 0.000277645
DFTCLEAN_CSPEC_PEAK_FREQ_0_3    =     1.43086817
DFTCLEAN_CSPEC_PEAK_POW_0_3     = 0.00295622
DFTCLEAN_CSPEC_PEAK_SNR_0_3     =      8650
DFTCLEAN_CSPEC_PEAK_FREQ_1_3    =     0.47427653
DFTCLEAN_CSPEC_PEAK_POW_1_3     = 0.000488863
DFTCLEAN_CSPEC_PEAK_SNR_1_3     =   1429.81
DFTCLEAN_CSPEC_PEAK_FREQ_2_3    =     2.34726688
DFTCLEAN_CSPEC_PEAK_POW_2_3     = 2.55442e-05
DFTCLEAN_CSPEC_PEAK_SNR_2_3     =   74.0001
DFTCLEAN_CSPEC_AVESPEC_3        = 3.41729e-07
DFTCLEAN_CSPEC_STDSPEC_3        = 2.56197e-07
DFTCLEAN_CSPEC_AVESPEC_NOCLIP_3 = 0.000309941
DFTCLEAN_CSPEC_STDSPEC_NOCLIP_3 = 5.52828e-05

EOF

$VARTOOLS -i EXAMPLES/4 -oneline -ascii \
    -Injectharm fix 0.697516 0 ampfix 0.1 phaserand 0 0 \
    -Injectharm fix 2.123456 0 ampfix 0.05 phaserand 0 0 \
    -Injectharm fix 0.426515 0 ampfix 0.01 phaserand 0 0 \
    -dftclean 4 maxfreq 10. outdspec EXAMPLES/OUTDIR1 \
        finddirtypeaks 3 clip 5. 1 \
        outwfunc EXAMPLES/OUTDIR1 \
        clean 0.5 5.0 outcbeam EXAMPLES/OUTDIR1 \
        outcspec EXAMPLES/OUTDIR1 \
        findcleanpeaks 3 clip 5. 1 \
        verboseout \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -ensemblerescalesig example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -ensemblerescalesig example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -chi2 -ensemblerescalesig 3. -chi2
EOF

cat > $goodout <<EOF
#Name Chi2_0 Weighted_Mean_Mag_0 SigmaRescaleFactor_1 Chi2_2 Weighted_Mean_Mag_2
EXAMPLES/1  34711.71793  10.24430   0.32888   3754.43599  10.24786
EXAMPLES/2   1709.50065  10.11178   0.34008    197.71560  10.11842
EXAMPLES/3     27.06322  10.16684   0.36339      3.57371  10.16674
EXAMPLES/4      5.19874  10.35137   0.35266      0.64655  10.35142
EXAMPLES/5      8.26418  10.43932   0.38819      1.24536  10.43964
EXAMPLES/6      3.94650  10.52748   0.40863      0.65899  10.52762
EXAMPLES/7     10.39941  10.56951   0.42085      1.84188  10.56968
EXAMPLES/8      4.19887  10.61132   0.42869      0.77164  10.61154
EXAMPLES/9      2.67020  10.73129   0.44677      0.53297  10.73140
EXAMPLES/10      3.72218  10.87763   0.48353      0.87025  10.87782
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -chi2 -ensemblerescalesig 3. -chi2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -expr example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -expr example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 -expr 'mag=sqrt(mag+5)' -o EXAMPLES/1.add
EOF

cat > $goodout <<EOF
EXAMPLES/1
EOF

$VARTOOLS -i EXAMPLES/1 -expr 'mag=sqrt(mag+5)' -o EXAMPLES/1.add \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -expr example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -expr example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -LS 0.1 10. 0.1 1 0 \
    -rms -chi2 \
    -expr 'mag2=mag' \
    -Killharm ls 0 0 0 \
    -rms -chi2 \
    -expr \
        'mag=(Npoints_5*(Chi2_6-Chi2_2)<-10000)*mag+
            (Npoints_5*(Chi2_6-Chi2_2)>=-10000)*mag2' \
    -o EXAMPLES/OUTDIR1 nameformat '%s.cleanharm'
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0 Mean_Mag_1 RMS_1 Expected_RMS_1 Npoints_1 Chi2_2 Weighted_Mean_Mag_2 Killharm_Mean_Mag_4 Killharm_Period_1_4 Killharm_Per1_Fundamental_Sincoeff_4 Killharm_Per1_Fundamental_Coscoeff_4 Killharm_Per1_Amplitude_4 Mean_Mag_5 RMS_5 Expected_RMS_5 Npoints_5 Chi2_6 Weighted_Mean_Mag_6
EXAMPLES/1     0.97821072 -5530.60640    0.76156   29.55922  10.24745   0.15944   0.00101  3122  34711.71793  10.24430  10.29306     0.97821072  -0.08947  -0.17167   0.38717  10.24061   0.08469   0.00101  3122   8276.59620  10.24430
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308  10.11802   0.03663   0.00102  3313   1709.50065  10.11178  10.12217     1.23440877   0.05008  -0.00222   0.10026  10.11176   0.00231   0.00102  3313      6.51484  10.11178
EXAMPLES/3     1.14786351  -23.48814    0.03471   10.70790  10.16674   0.00490   0.00104  3417     27.06322  10.16684  10.16696     1.14786351  -0.00104   0.00073   0.00253  10.16671   0.00479   0.00104  3417     26.12389  10.16684
EXAMPLES/4     0.99383709  -90.59677    0.12488   11.63276  10.35142   0.00209   0.00114  3227      5.19874  10.35137  10.35322     0.99383709  -0.00080   0.00242   0.00509  10.35138   0.00204   0.00114  3227      4.54950  10.35137
EXAMPLES/5     7.06979568  -86.82830    0.10042   11.03518  10.43962   0.00288   0.00114  3903      8.26418  10.43932  10.43952     7.06979568   0.00020   0.00127   0.00257  10.43961   0.00278   0.00114  3903      7.43429  10.43932
EXAMPLES/6     0.96009571  -58.38646    0.06910    9.76922  10.52762   0.00209   0.00121  3933      3.94650  10.52748  10.52778     0.96009571  -0.00046   0.00070   0.00167  10.52756   0.00202   0.00121  3933      3.67381  10.52748
EXAMPLES/7     0.14747089  -12.56404    0.01933    4.85468  10.56966   0.00349   0.00116  3626     10.39941  10.56951  10.56957     0.14747089   0.00061  -0.00023   0.00130  10.56965   0.00346   0.00116  3626     10.19836  10.56951
EXAMPLES/8     0.93696087  -79.26500    0.09115    9.35161  10.61152   0.00225   0.00125  3957      4.19887  10.61132  10.61128     0.93696087  -0.00029   0.00087   0.00184  10.61152   0.00215   0.00125  3957      3.81615  10.61132
EXAMPLES/9     7.06979568  -48.29326    0.05781   11.13720  10.73139   0.00187   0.00133  3954      2.67020  10.73129  10.73143     7.06979568  -0.00005   0.00066   0.00132  10.73137   0.00182   0.00133  3954      2.51585  10.73129
EXAMPLES/10     0.96906857  -52.91818    0.06257    9.66926  10.87781   0.00236   0.00143  3974      3.72218  10.87763  10.87782     0.96906857  -0.00078  -0.00048   0.00183  10.87775   0.00230   0.00143  3974      3.48930  10.87763
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -LS 0.1 10. 0.1 1 0 \
    -rms -chi2 \
    -expr 'mag2=mag' \
    -Killharm ls 0 0 0 \
    -rms -chi2 \
    -expr \
        'mag=(Npoints_5*(Chi2_6-Chi2_2)<-10000)*mag+
            (Npoints_5*(Chi2_6-Chi2_2)>=-10000)*mag2' \
    -o EXAMPLES/OUTDIR1 nameformat '%s.cleanharm' \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -expr example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -expr example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 \
    -expr 'flux=10^(-0.4*(mag-25.0))' \
    -stats flux median \
    -expr 'flux=flux/STATS_flux_MEDIAN_1' \
    -stats flux,mag median,stddev \
    -oneline
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/1
STATS_flux_MEDIAN_1 = 842674.79516438092
STATS_flux_MEDIAN_3 = 1
STATS_flux_STDDEV_3 = 0.12908654281197893
STATS_mag_MEDIAN_3  = 10.18585
STATS_mag_STDDEV_3  = 0.15946976931434603

EOF

$VARTOOLS -i EXAMPLES/1 \
    -expr 'flux=10^(-0.4*(mag-25.0))' \
    -stats flux median \
    -expr 'flux=flux/STATS_flux_MEDIAN_1' \
    -stats flux,mag median,stddev \
    -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -FFT example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FFT example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/11 \
    -FFT mag NULL fftreal fftimag \
    -rms \
    -expr \
      'fftreal=(NR>(Npoints_1/500.0))*(NR<(Npoints_1*499.0/500.0))*fftreal' \
    -expr \
      'fftimag=(NR>(Npoints_1/500.0))*(NR<(Npoints_1*499.0/500.0))*fftimag' \
    -IFFT fftreal fftimag mag_filter NULL \
    -o EXAMPLES/11.highpassfftfilter columnformat t,mag_filter 
EOF

cat > $goodout <<EOF
EXAMPLES/11   0.00070   0.76113   0.00100 100000
EOF

$VARTOOLS -i EXAMPLES/11 \
    -FFT mag NULL fftreal fftimag \
    -rms \
    -expr \
      'fftreal=(NR>(Npoints_1/500.0))*(NR<(Npoints_1*499.0/500.0))*fftreal' \
    -expr \
      'fftimag=(NR>(Npoints_1/500.0))*(NR<(Npoints_1*499.0/500.0))*fftimag' \
    -IFFT fftreal fftimag mag_filter NULL \
    -o EXAMPLES/11.highpassfftfilter columnformat t,mag_filter \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -FFT example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -FFT example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 \
    -resample splinemonotonic gaps percentile_sep 80 bspline \
    -FFT mag NULL fftreal fftimag \
    -rms \
    -expr 'fftreal1=(NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftreal' \
    -expr 'fftimag1=(NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftimag' \
    -IFFT fftreal1 fftimag1 mag_filter NULL \
    -expr 'fftreal2=fftreal-((NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftreal)' \
    -expr 'fftimag2=fftimag-((NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftimag)' \
    -IFFT fftreal2 fftimag2 mag_filter2 NULL \
    -resample linear file fix EXAMPLES/2 column 1 \
    -expr 'mag_filter=mag_filter+Mean_Mag_2' \
    -o EXAMPLES/2.fftfilter columnformat t,mag_filter,mag_filter2,mag 
EOF

cat > $goodout <<EOF
EXAMPLES/2  10.11155   0.02901   0.00028 66186
EOF

$VARTOOLS -i EXAMPLES/2 \
    -resample splinemonotonic gaps percentile_sep 80 bspline \
    -FFT mag NULL fftreal fftimag \
    -rms \
    -expr 'fftreal1=(NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftreal' \
    -expr 'fftimag1=(NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftimag' \
    -IFFT fftreal1 fftimag1 mag_filter NULL \
    -expr 'fftreal2=fftreal-((NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftreal)' \
    -expr 'fftimag2=fftimag-((NR>(Npoints_2/10.0))*(NR<(Npoints_2*9.0/10.0))*fftimag)' \
    -IFFT fftreal2 fftimag2 mag_filter2 NULL \
    -resample linear file fix EXAMPLES/2 column 1 \
    -expr 'mag_filter=mag_filter+Mean_Mag_2' \
    -o EXAMPLES/2.fftfilter columnformat t,mag_filter,mag_filter2,mag \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -findblends example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -findblends example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_testblend -header \
    -LS 0.1 10. 0.1 1 0 \
    -findblends 2.0 fixcolumn LS_Period_1_0 
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0 FindBlends_Period_1 FindBlends_LCname_1 FindBlends_FluxAmp_1
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308     1.23440877 EXAMPLES/2     82314
EXAMPLES/2.testblend     1.23440877 -1481.99951    0.87328   43.35308     1.23440877 EXAMPLES/2     82314
EOF

$VARTOOLS -l EXAMPLES/lc_list_testblend -header \
    -LS 0.1 10. 0.1 1 0 \
    -findblends 2.0 fixcolumn LS_Period_1_0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -fluxtomag example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -fluxtomag example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/kplr000757076-2009166043257_llc.fits \
    -readformat 0 1 10 11 \
    -fluxtomag 25.0 0 \
    -o EXAMPLES/OUTDIR1/kplr000757076-2009166043257_llc.asc.txt
EOF

cat > $goodout <<EOF
EXAMPLES/kplr000757076-2009166043257_llc.fits
EOF

$VARTOOLS -i EXAMPLES/kplr000757076-2009166043257_llc.fits \
    -readformat 0 1 10 11 \
    -fluxtomag 25.0 0 \
    -o EXAMPLES/OUTDIR1/kplr000757076-2009166043257_llc.asc.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -GetLSAmpThresh example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -GetLSAmpThresh example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline \
    -LS 0.1 10. 0.1 1 0 \
    -Killharm ls 0 0 0 fitonly \
    -GetLSAmpThresh ls 0.1 -100 harm 0 0
EOF

cat > $goodout <<EOF
Name                                 = EXAMPLES/2
LS_Period_1_0                        =     1.23440877
Log10_LS_Prob_1_0                    = -4000.59209
LS_Periodogram_Value_1_0             =    0.99619
LS_SNR_1_0                           =   45.98308
Killharm_Mean_Mag_1                  =  10.12217
Killharm_Period_1_1                  =     1.23440877
Killharm_Per1_Fundamental_Sincoeff_1 =   0.05008
Killharm_Per1_Fundamental_Coscoeff_1 =  -0.00222
Killharm_Per1_Amplitude_1            =   0.10026
LS_AmplitudeScaleFactor_2            =   0.02425
LS_MinimumAmplitude_2                =   0.00243

EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -LS 0.1 10. 0.1 1 0 \
    -Killharm ls 0 0 0 fitonly \
    -GetLSAmpThresh ls 0.1 -100 harm 0 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -if example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -if example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -rms \
    -if 'RMS_0>10*Expected_RMS_0' \
        -if 'RMS_0 > 0.1' \
            -stats mag stddev \
        -else \
            -stats mag pct30 \
        -fi \
    -elif 'Npoints_0>3900' \
        -stats mag kurtosis \
    -else \
        -rms \
    -fi \
    -header
EOF

cat > $goodout <<EOF
#Name Mean_Mag_0 RMS_0 Expected_RMS_0 Npoints_0 STATS_mag_STDDEV_3 STATS_mag_PCT30.00_5 STATS_mag_KURTOSIS_8 Mean_Mag_10 RMS_10 Expected_RMS_10 Npoints_10
EXAMPLES/1  10.24745   0.15944   0.00101  3122 0.15946976931434603 0 0   0.00000   0.00000   0.00000     0
EXAMPLES/2  10.11802   0.03663   0.00102  3313 0 10.0855 0   0.00000   0.00000   0.00000     0
EXAMPLES/3  10.16674   0.00490   0.00104  3417 0 0 0  10.16674   0.00490   0.00104  3417
EXAMPLES/4  10.35142   0.00209   0.00114  3227 0 0 0  10.35142   0.00209   0.00114  3227
EXAMPLES/5  10.43962   0.00288   0.00114  3903 0 0 4.3605470261901687   0.00000   0.00000   0.00000     0
EXAMPLES/6  10.52762   0.00209   0.00121  3933 0 0 4.0802664679027298   0.00000   0.00000   0.00000     0
EXAMPLES/7  10.56966   0.00349   0.00116  3626 0 0 0  10.56966   0.00349   0.00116  3626
EXAMPLES/8  10.61152   0.00225   0.00125  3957 0 0 3.3159700561447285   0.00000   0.00000   0.00000     0
EXAMPLES/9  10.73139   0.00187   0.00133  3954 0 0 6.745669809252357   0.00000   0.00000   0.00000     0
EXAMPLES/10  10.87781   0.00236   0.00143  3974 0 0 4.0178189593727724   0.00000   0.00000   0.00000     0
EOF

$VARTOOLS -l EXAMPLES/lc_list -rms \
    -if 'RMS_0>10*Expected_RMS_0' \
        -if 'RMS_0 > 0.1' \
            -stats mag stddev \
        -else \
            -stats mag pct30 \
        -fi \
    -elif 'Npoints_0>3900' \
        -stats mag kurtosis \
    -else \
        -rms \
    -fi \
    -header \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Injectharm example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injectharm example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 -randseed 1 -oneline \
    -Injectharm rand 1.0 5.0 \
        0 amplogrand 0.01 0.1 phaserand \
        0 1 EXAMPLES/OUTDIR1 \
    -LS 0.1 10.0 0.1 1 0
EOF

cat > $goodout <<EOF
Name                           = EXAMPLES/3
Injectharm_Period_0            =     4.36075087
Injectharm_Fundamental_Amp_0   =   0.02480
Injectharm_Fundamental_Phase_0 =   0.78310
LS_Period_1_1                  =     4.38128183
Log10_LS_Prob_1_1              = -1910.50094
LS_Periodogram_Value_1_1       =    0.92429
LS_SNR_1_1                     =   41.57518

EOF

$VARTOOLS -i EXAMPLES/3 -randseed 1 -oneline \
    -Injectharm rand 1.0 5.0 \
        0 amplogrand 0.01 0.1 phaserand \
        0 1 EXAMPLES/OUTDIR1 \
    -LS 0.1 10.0 0.1 1 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Injectharm example 2; This version differs from the example on the
#  website by not running with the -parallel option. Using random numbers
#  and -parallel together leads to non-reproducible output which would break
#  this test.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injectharm example 2" > /dev/stderr

cat > $testc <<EOF
echo EXAMPLES/4 | \
    gawk '{amp = 0.25; \
        for(i=1; i <= 10; i += 1) { \
            print \$1, amp; amp = amp*0.5; \
        }}' | \
    ./vartools -l - -header -numbercolumns \
    -randseed 2 \
    -Injectharm fix 0.514333 10 \
        amplist phaserand \
        ampfix 0.47077 amprel phasefix 0.60826 phaserel \
        ampfix 0.35916 amprel phasefix 0.26249 phaserel \
        ampfix 0.23631 amprel phasefix -0.06843 phaserel \
        ampfix 0.16353 amprel phasefix 0.60682 phaserel \
        ampfix 0.10621 amprel phasefix 0.28738 phaserel \
        ampfix 0.06203 amprel phasefix 0.95751 phaserel \
        ampfix 0.03602 amprel phasefix 0.58867 phaserel \
        ampfix 0.02900 amprel phasefix 0.22322 phaserel \
        ampfix 0.01750 amprel phasefix 0.94258 phaserel \
        ampfix 0.00768 amprel phasefix 0.66560 phaserel \
        0 0 \
    -o EXAMPLES/OUTDIR1 nameformat InjectRRLyrae.%d.txt \
    -LS 0.1 10.0 0.01 2 0 \
    -aov_harm 2 0.1 10.0 0.1 0.01 2 0 | \
    gawk '{print \$1, \$2, \$3, \$25, \$28, \$33, \$35}'
EOF

cat > $goodout <<EOF
#1_Name 2_Injectharm_Period_0 3_Injectharm_Fundamental_Amp_0 25_LS_Period_1_2 28_LS_SNR_1_2 33_Period_1_3 35_AOV_HARM_SNR_1_3
EXAMPLES/4 0.51433300 0.25000 0.51433699 27.44130 0.51431981 127.663
EXAMPLES/4 0.51433300 0.12500 0.51510351 33.13344 0.51449853 161.823
EXAMPLES/4 0.51433300 0.06250 0.51399704 32.28413 0.51415838 135.203
EXAMPLES/4 0.51433300 0.03125 0.51416696 27.09540 0.51424337 114.268
EXAMPLES/4 0.51433300 0.01562 0.51399704 24.76528 0.51432840 122.375
EXAMPLES/4 0.51433300 0.00781 0.51416696 24.94100 0.51432840 88.0958
EXAMPLES/4 0.51433300 0.00391 0.51382724 24.25570 0.51390355 49.235
EXAMPLES/4 0.51433300 0.00195 1.06567664 22.61650 1.06783462 21.7288
EXAMPLES/4 0.51433300 0.00098 0.99383709 13.90822 0.99317043 14.0428
EXAMPLES/4 0.51433300 0.00049 0.99479057 12.94206 0.99412262 13.758
EOF

echo EXAMPLES/4 | \
    gawk '{amp = 0.25; \
        for(i=1; i <= 10; i += 1) { \
            print $1, amp; amp = amp*0.5; \
        }}' | \
    $VARTOOLS -l - -header -numbercolumns \
    -randseed 2 \
    -Injectharm fix 0.514333 10 \
        amplist phaserand \
        ampfix 0.47077 amprel phasefix 0.60826 phaserel \
        ampfix 0.35916 amprel phasefix 0.26249 phaserel \
        ampfix 0.23631 amprel phasefix -0.06843 phaserel \
        ampfix 0.16353 amprel phasefix 0.60682 phaserel \
        ampfix 0.10621 amprel phasefix 0.28738 phaserel \
        ampfix 0.06203 amprel phasefix 0.95751 phaserel \
        ampfix 0.03602 amprel phasefix 0.58867 phaserel \
        ampfix 0.02900 amprel phasefix 0.22322 phaserel \
        ampfix 0.01750 amprel phasefix 0.94258 phaserel \
        ampfix 0.00768 amprel phasefix 0.66560 phaserel \
        0 0 \
    -o EXAMPLES/OUTDIR1 nameformat InjectRRLyrae.%d.txt \
    -LS 0.1 10.0 0.01 2 0 \
    -aov_harm 2 0.1 10.0 0.1 0.01 2 0 | \
    gawk '{print $1, $2, $3, $25, $28, $33, $35}' \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Injecttransit example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injecttransit example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 -oneline -randseed 1 \
    -Injecttransit lograndfreq 0.2 2.0 \
        Rpfix 1.0 Mpfix 1.0 \
        phaserand sinirand \
        eomega efix 0. ofix 0. \
        Mstarfix 1.0 Rstarfix 1.0 \
        quad ldfix 0.3471 0.3180 \
        1 EXAMPLES/OUTDIR1 \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 1 EXAMPLES/OUTDIR1 \
        1 fittrap
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3
Injecttransit_Period_0       =     0.72240757
Injecttransit_Rp_0           =   1.00000
Injecttransit_Mp_0           =   1.00000
Injecttransit_phase_0        =   0.39438
Injecttransit_sin_i_0        =   0.96568
Injecttransit_h_0            =   0.00000
Injecttransit_k_0            =   0.00000
Injecttransit_Mstar_0        =   1.00000
Injecttransit_Rstar_0        =   1.00000
Injecttransit_ld_1_0         =   0.34710
Injecttransit_ld_2_0         =   0.31800
BLS_Period_1_1               =     0.72239761
BLS_Tc_1_1                   = 53725.889333375417
BLS_SN_1_1                   =  37.03134
BLS_SR_1_1                   =   0.00159
BLS_SDE_1_1                  =   5.93300
BLS_Depth_1_1                =   0.00935
BLS_Qtran_1_1                =   0.05315
BLS_Qingress_1_1             =   0.19369
BLS_OOTmag_1_1               =  10.16683
BLS_i1_1_1                   =   0.96375
BLS_i2_1_1                   =   1.01691
BLS_deltaChi2_1_1            = -10847.39428
BLS_fraconenight_1_1         =   0.29405
BLS_Npointsintransit_1_1     =   179
BLS_Ntransits_1_1            =    10
BLS_Npointsbeforetransit_1_1 =   227
BLS_Npointsaftertransit_1_1  =   186
BLS_Rednoise_1_1             =   0.00165
BLS_Whitenoise_1_1           =   0.00465
BLS_SignaltoPinknoise_1_1    =  14.88667
BLS_Period_invtransit_1      =     1.25145489
BLS_deltaChi2_invtransit_1   = -2806.09675
BLS_MeanMag_1                =  10.16718

EOF

$VARTOOLS -i EXAMPLES/3 -oneline -randseed 1 \
    -Injecttransit lograndfreq 0.2 2.0 \
        Rpfix 1.0 Mpfix 1.0 \
        phaserand sinirand \
        eomega efix 0. ofix 0. \
        Mstarfix 1.0 Rstarfix 1.0 \
        quad ldfix 0.3471 0.3180 \
        1 EXAMPLES/OUTDIR1 \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 1 EXAMPLES/OUTDIR1 \
        1 fittrap \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Jstet example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Jstet example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -Jstet 0.5 EXAMPLES/dates_tfa
EOF

cat > $goodout <<EOF
#Name Jstet_0 Kurtosis_0 Lstet_0
EXAMPLES/1  98.13279   0.96779  94.97154
EXAMPLES/2  30.19309   0.94719  28.59852
EXAMPLES/3   0.65597   0.92816   0.60885
EXAMPLES/4   0.34402   0.84500   0.29070
EXAMPLES/5   0.58730   0.92120   0.54102
EXAMPLES/6   0.34455   0.93794   0.32317
EXAMPLES/7   0.41754   0.92501   0.38623
EXAMPLES/8   0.46381   0.96124   0.44583
EXAMPLES/9   0.22075   0.80997   0.17880
EXAMPLES/10   0.25784   0.92806   0.23929
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -Jstet 0.5 EXAMPLES/dates_tfa \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Jstet skipnormalize: Stetson's original J / L (no sum_w/wkmax rescaling)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Jstet skipnormalize" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \\
    -Jstet 0.5 skipnormalize
EOF

cat > $goodout <<EOF
#Name Jstet_0 Kurtosis_0 Lstet_0
EXAMPLES/1 143.84598   0.96779 139.21213
EXAMPLES/2  41.68871   0.94719  39.48703
EXAMPLES/3   0.87797   0.92816   0.81490
EXAMPLES/4   0.48776   0.84500   0.41215
EXAMPLES/5   0.68760   0.92120   0.63342
EXAMPLES/6   0.40030   0.93794   0.37546
EXAMPLES/7   0.52631   0.92501   0.48684
EXAMPLES/8   0.53557   0.96124   0.51481
EXAMPLES/9   0.25510   0.80997   0.20663
EXAMPLES/10   0.29646   0.92806   0.27513
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -Jstet 0.5 skipnormalize \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Killharm example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Killharm example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline \
    -LS 0.1 10. 0.1 1 0 \
    -rms -chi2 \
    -Killharm ls 0 0 0 \
    -rms -chi2
EOF

cat > $goodout <<EOF
Name                                 = EXAMPLES/2
LS_Period_1_0                        =     1.23440877
Log10_LS_Prob_1_0                    = -4000.59209
LS_Periodogram_Value_1_0             =    0.99619
LS_SNR_1_0                           =   45.98308
Mean_Mag_1                           =  10.11802
RMS_1                                =   0.03663
Expected_RMS_1                       =   0.00102
Npoints_1                            =  3313
Chi2_2                               =   1709.50065
Weighted_Mean_Mag_2                  =  10.11178
Killharm_Mean_Mag_3                  =  10.12217
Killharm_Period_1_3                  =     1.23440877
Killharm_Per1_Fundamental_Sincoeff_3 =   0.05008
Killharm_Per1_Fundamental_Coscoeff_3 =  -0.00222
Killharm_Per1_Amplitude_3            =   0.10026
Mean_Mag_4                           =  10.11176
RMS_4                                =   0.00231
Expected_RMS_4                       =   0.00102
Npoints_4                            =  3313
Chi2_5                               =      6.51484
Weighted_Mean_Mag_5                  =  10.11178

EOF

$VARTOOLS -i EXAMPLES/2 -oneline \
    -LS 0.1 10. 0.1 1 0 \
    -rms -chi2 \
    -Killharm ls 0 0 0 \
    -rms -chi2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Killharm example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Killharm example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/M3.V006.lc -oneline \
    -Killharm fix 1 0.514333 10 0 1 \
        EXAMPLES/OUTDIR1/ fitonly outRphi
EOF

cat > $goodout <<EOF
Name                            = EXAMPLES/M3.V006.lc
Killharm_Mean_Mag_0             =  15.77123
Killharm_Period_1_0             =     0.51433300
Killharm_Per1_Fundamental_Amp_0 =   0.38041
Killharm_Per1_Fundamental_Phi_0 =  -0.07662
Killharm_Per1_Harm_R_2_1_0      =   0.47077
Killharm_Per1_Harm_Phi_2_1_0    =   0.60826
Killharm_Per1_Harm_R_3_1_0      =   0.35917
Killharm_Per1_Harm_Phi_3_1_0    =   0.26249
Killharm_Per1_Harm_R_4_1_0      =   0.23631
Killharm_Per1_Harm_Phi_4_1_0    =  -0.06843
Killharm_Per1_Harm_R_5_1_0      =   0.16353
Killharm_Per1_Harm_Phi_5_1_0    =   0.60682
Killharm_Per1_Harm_R_6_1_0      =   0.10621
Killharm_Per1_Harm_Phi_6_1_0    =   0.28738
Killharm_Per1_Harm_R_7_1_0      =   0.06203
Killharm_Per1_Harm_Phi_7_1_0    =   0.95751
Killharm_Per1_Harm_R_8_1_0      =   0.03602
Killharm_Per1_Harm_Phi_8_1_0    =   0.58867
Killharm_Per1_Harm_R_9_1_0      =   0.02900
Killharm_Per1_Harm_Phi_9_1_0    =   0.22322
Killharm_Per1_Harm_R_10_1_0     =   0.01750
Killharm_Per1_Harm_Phi_10_1_0   =   0.94258
Killharm_Per1_Harm_R_11_1_0     =   0.00768
Killharm_Per1_Harm_Phi_11_1_0   =   0.66560
Killharm_Per1_Amplitude_0       =   1.11128

EOF

$VARTOOLS -i EXAMPLES/M3.V006.lc -oneline \
    -Killharm fix 1 0.514333 10 0 1 \
        EXAMPLES/OUTDIR1/ fitonly outRphi \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -linfit example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -linfit example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 \
    -stats t min \
    -expr t0=STATS_t_MIN_0 \
    -linfit 'a*(t-t0)^2+b*(t-t0)+c' 'a,b,c' \
    -oneline
EOF

cat > $goodout <<EOF
Name          = EXAMPLES/1
STATS_t_MIN_0 = 53725.173920000001
Linfit_a_2    = 0.00025540627746042932
Linfit_erra_2 = 1.9561241332987699e-07
Linfit_b_2    = 0.0097933162509034055
Linfit_errb_2 = 5.9117874714733109e-06
Linfit_c_2    = 10.083037598482507
Linfit_errc_2 = 3.2584974556662493e-05

EOF

$VARTOOLS -i EXAMPLES/1 \
    -stats t min \
    -expr t0=STATS_t_MIN_0 \
    -linfit 'a*(t-t0)^2+b*(t-t0)+c' 'a,b,c' \
    -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -LS example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -LS example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -ascii \
    -LS 0.1 10. 0.1 5 1 EXAMPLES/OUTDIR1 whiten clip 5. 1
EOF

cat > $goodout <<EOF
Name                     = EXAMPLES/2
LS_Period_1_0            =     1.23440877
Log10_LS_Prob_1_0        = -4000.59209
LS_Periodogram_Value_1_0 =    0.99619
LS_SNR_1_0               =  116.60562
LS_Period_2_0            =     0.55747493
Log10_LS_Prob_2_0        =  -85.74406
LS_Periodogram_Value_2_0 =    0.11152
LS_SNR_2_0               =   14.48656
LS_Period_3_0            =     0.54669773
Log10_LS_Prob_3_0        =  -42.14997
LS_Periodogram_Value_3_0 =    0.05837
LS_SNR_3_0               =    8.23508
LS_Period_4_0            =     0.33412568
Log10_LS_Prob_4_0        =  -33.07258
LS_Periodogram_Value_4_0 =    0.04868
LS_SNR_4_0               =    9.78596
LS_Period_5_0            =     0.25922584
Log10_LS_Prob_5_0        =  -24.23642
LS_Periodogram_Value_5_0 =    0.03682
LS_SNR_5_0               =    9.51180

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -ascii \
    -LS 0.1 10. 0.1 5 1 EXAMPLES/OUTDIR1 whiten clip 5. 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -MandelAgolTransit example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -MandelAgolTransit example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -MandelAgolTransit bls quad 0.3471 0.3180 \
        1 1 1 1 0 0 1 0 0 0 0 1 EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3.transit
BLS_Period_1_0               =     2.12312625
BLS_Tc_1_0                   = 53727.297046247397
BLS_SN_1_0                   =  38.39425
BLS_SR_1_0                   =   0.00237
BLS_SDE_1_0                  =   4.77204
BLS_Depth_1_0                =   0.01136
BLS_Qtran_1_0                =   0.03000
BLS_i1_1_0                   =   0.98500
BLS_i2_1_0                   =   1.01000
BLS_deltaChi2_1_0            = -24130.93833
BLS_fraconenight_1_0         =   0.42662
BLS_Npointsintransit_1_0     =   146
BLS_Ntransits_1_0            =     4
BLS_Npointsbeforetransit_1_0 =   106
BLS_Npointsaftertransit_1_0  =   120
BLS_Rednoise_1_0             =   0.00158
BLS_Whitenoise_1_0           =   0.00465
BLS_SignaltoPinknoise_1_0    =  12.94447
BLS_Period_invtransit_0      =     1.14599569
BLS_deltaChi2_invtransit_0   = -3289.67397
BLS_MeanMag_0                =  10.16740
MandelAgolTransit_Period_1   =     2.12328176
MandelAgolTransit_T0_1       = 53727.29695831
MandelAgolTransit_r_1        =   0.09789
MandelAgolTransit_a_1        =   9.35954
MandelAgolTransit_bimpact_1  =   0.33094
MandelAgolTransit_inc_1      =  87.97368
MandelAgolTransit_e_1        =   0.00000
MandelAgolTransit_omega_1    =   0.00000
MandelAgolTransit_mconst_1   =  10.16687
MandelAgolTransit_ldcoeff1_1 =   0.34710
MandelAgolTransit_ldcoeff2_1 =   0.31800
MandelAgolTransit_chi2_1     =  27.06054

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -MandelAgolTransit bls quad 0.3471 0.3180 \
        1 1 1 1 0 0 1 0 0 0 0 1 EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -medianfilter example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -medianfilter example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 -oneline -chi2 \
    -savelc \
    -medianfilter 0.05 \
    -chi2 -o EXAMPLES/OUTDIR1/1.medianhighpass \
    -restorelc 1 \
    -medianfilter 0.05 replace \
    -chi2 -o EXAMPLES/OUTDIR1/1.medianlowpass
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/1
Chi2_0              =  34711.71793
Weighted_Mean_Mag_0 =  10.24430
Chi2_3              =      5.95454
Weighted_Mean_Mag_3 =  -0.00009
Chi2_7              =  34727.65120
Weighted_Mean_Mag_7 =  10.24440

EOF

$VARTOOLS -i EXAMPLES/1 -oneline -chi2 \
    -savelc \
    -medianfilter 0.05 \
    -chi2 -o EXAMPLES/OUTDIR1/1.medianhighpass \
    -restorelc 1 \
    -medianfilter 0.05 replace \
    -chi2 -o EXAMPLES/OUTDIR1/1.medianlowpass \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -medianfilter maskpoints
testnumber=$((testnumber+1))
echo "$testnumber. Testing -medianfilter maskpoints" > /dev/stderr

cat > $testc <<EOF
printf '1 1 1 1\n2 2 1 1\n3 50 1 0\n4 3 1 1\n5 4 1 1\n' | ./vartools -i - -oneline \\
    -inputlcformat t:1,mag:2,err:3,mask:4 \\
    -medianfilter 1.5 replace maskpoints mask \\
    -stats mag sum,median
# point 3 (the outlier) is masked out of each running-median window; its own
# value is still replaced.  Without maskpoints the result would be 14 / 3.
EOF

cat > $goodout <<EOF
Name               = stdin
STATS_mag_SUM_1    = 12.5
STATS_mag_MEDIAN_1 = 2.5

EOF

printf '1 1 1 1\n2 2 1 1\n3 50 1 0\n4 3 1 1\n5 4 1 1\n' | $VARTOOLS -i - -oneline \
    -inputlcformat t:1,mag:2,err:3,mask:4 \
    -medianfilter 1.5 replace maskpoints mask \
    -stats mag sum,median \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -microlens example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -microlens example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/4.microlensinject -oneline \
    -microlens f0 auto f1 auto u0 auto t0 auto tmax auto \
        omodel EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name                   = EXAMPLES/4.microlensinject
Microlens_f0_0         = 7.242316197338e-05
Microlens_f1_0         = 7.5541525219661e-05
Microlens_u0_0         = 7.242316197338e-05
Microlens_t0_0         = 3.9109521538222
Microlens_tmax_0       = 53740.494617109
Microlens_chi2perdof_0 = 4.4674961258953

EOF

$VARTOOLS -i EXAMPLES/4.microlensinject -oneline \
    -microlens f0 auto f1 auto u0 auto t0 auto tmax auto \
        omodel EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -nonlinfit example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 \
    -stats t min,max \
    -expr t1=STATS_t_MIN_0 \
    -expr 'Dt=(STATS_t_MAX_0-STATS_t_MIN_0)' \
    -expr 'mag=mag+0.1*exp(-0.5*((t-(t1+Dt*0.2))/(Dt*0.05))^2)' \
    -nonlinfit 'a+b*exp(-(t-c)^2/(2*d^2))' \
        'c=(t1+Dt*0.3):(0.1*Dt),d=(Dt*0.1):(0.1*Dt)' \
        linfit a,b amoeba omodel EXAMPLES/OUTDIR1/ \
    -oneline
EOF

cat > $goodout <<EOF
Name                     = EXAMPLES/3
STATS_t_MIN_0            = 53725.173920000001
STATS_t_MAX_0            = 53756.281021000003
Nonlinfit_HasConverged_4 = 1
Nonlinfit_c_BestFit_4    = 53731.405628420733
Nonlinfit_c_Err_4        = 0.00090197861656010614
Nonlinfit_d_BestFit_4    = 1.4997722086319381
Nonlinfit_d_Err_4        = 0.0011353562531547948
Nonlinfit_a_BestFit_4    = 10.167328282857785
Nonlinfit_a_Err_4        = 1.7957444863607521e-05
Nonlinfit_b_BestFit_4    = 0.10065045055297883
Nonlinfit_b_Err_4        = 4.8262250106865319e-05
Nonlinfit_BestFit_Chi2_4 = 90077.830712742856

EOF

$VARTOOLS -i EXAMPLES/3 \
    -stats t min,max \
    -expr t1=STATS_t_MIN_0 \
    -expr 'Dt=(STATS_t_MAX_0-STATS_t_MIN_0)' \
    -expr 'mag=mag+0.1*exp(-0.5*((t-(t1+Dt*0.2))/(Dt*0.05))^2)' \
    -nonlinfit 'a+b*exp(-(t-c)^2/(2*d^2))' \
        'c=(t1+Dt*0.3):(0.1*Dt),d=(Dt*0.1):(0.1*Dt)' \
        linfit a,b amoeba omodel EXAMPLES/OUTDIR1/ \
    -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -nonlinfit example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 \
    -randseed 1 \
    -stats t min,max \
    -expr t1=STATS_t_MIN_0 \
    -expr 'Dt=(STATS_t_MAX_0-STATS_t_MIN_0)' \
    -expr 'mag=mag+0.1*exp(-0.5*((t-(t1+Dt*0.2))/(Dt*0.05))^2)' \
    -nonlinfit 'a+b*exp(-(t-c)^2/(2*d^2))' \
        'a=10.167:0.0002,b=0.1:0.0008,c=(t1+Dt*0.2):(0.005),d=(Dt*0.05):(0.016)' \
        mcmc Nlinkstotal 10000 outchains EXAMPLES/OUTDIR1/ \
    -oneline
EOF

cat > $goodout <<EOF
Name                     = EXAMPLES/3
STATS_t_MIN_0            = 53725.173920000001
STATS_t_MAX_0            = 53756.281021000003
Nonlinfit_a_BestFit_4    = 10.16733595824326
Nonlinfit_b_BestFit_4    = 0.10068199797234947
Nonlinfit_c_BestFit_4    = 53731.405627923843
Nonlinfit_d_BestFit_4    = 1.4997732382607727
Nonlinfit_BestFit_Chi2_4 = 90077.83071503813
Nonlinfit_a_MEDIAN_4     = 10.167339206527549
Nonlinfit_a_STDDEV_4     = 2.1634712351800478e-05
Nonlinfit_b_MEDIAN_4     = 0.10071313795015273
Nonlinfit_b_STDDEV_4     = 7.5501039462404719e-05
Nonlinfit_c_MEDIAN_4     = 53731.40592424116
Nonlinfit_c_STDDEV_4     = 0.0010974050260291169
Nonlinfit_d_MEDIAN_4     = 1.4987003116627102
Nonlinfit_d_STDDEV_4     = 0.001632159684888244

EOF

$VARTOOLS -i EXAMPLES/3 \
    -randseed 1 \
    -stats t min,max \
    -expr t1=STATS_t_MIN_0 \
    -expr 'Dt=(STATS_t_MAX_0-STATS_t_MIN_0)' \
    -expr 'mag=mag+0.1*exp(-0.5*((t-(t1+Dt*0.2))/(Dt*0.05))^2)' \
    -nonlinfit 'a+b*exp(-(t-c)^2/(2*d^2))' \
        'a=10.167:0.0002,b=0.1:0.0008,c=(t1+Dt*0.2):(0.005),d=(Dt*0.05):(0.016)' \
        mcmc Nlinkstotal 10000 outchains EXAMPLES/OUTDIR1/ \
    -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -o example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -o example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -LS 0.1 100.0 0.1 1 0 \
    -expr phase=t \
    -changevariable t phase \
    -Phase ls \
    -o EXAMPLES/OUTDIR1 \
        nameformat "file_%s_%05d_simout.txt" \
        columnformat "t:%11.5f,phase:%8.5f,mag:%7.4f,err:%7.4f"
EOF

cat > $goodout <<EOF
#Name LS_Period_1_0 Log10_LS_Prob_1_0 LS_Periodogram_Value_1_0 LS_SNR_1_0
EXAMPLES/1    77.76775250 -5710.91013    0.99392   38.81513
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308
EXAMPLES/3    18.29829471  -26.09202    0.03822   11.87999
EXAMPLES/4     0.99383709  -90.59677    0.12488   11.63276
EXAMPLES/5     7.06979568  -86.82830    0.10042   11.03518
EXAMPLES/6    22.21935786  -59.44675    0.07034    9.96198
EXAMPLES/7     0.14747089  -12.56404    0.01933    4.85468
EXAMPLES/8     0.93696087  -79.26500    0.09115    9.35161
EXAMPLES/9     7.06979568  -48.29326    0.05781   11.13720
EXAMPLES/10     0.96906857  -52.91818    0.06257    9.66926
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -LS 0.1 100.0 0.1 1 0 \
    -expr phase=t \
    -changevariable t phase \
    -Phase ls \
    -o EXAMPLES/OUTDIR1 \
        nameformat "file_%s_%05d_simout.txt" \
        columnformat "t:%11.5f,phase:%8.5f,mag:%7.4f,err:%7.4f" \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Phase example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Phase example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -header \
    -Phase fix 1.2354 \
    -o EXAMPLES/OUTDIR1/2.phase.txt
EOF

cat > $goodout <<EOF
#Name
EXAMPLES/2
EOF

$VARTOOLS -i EXAMPLES/2 -header \
    -Phase fix 1.2354 \
    -o EXAMPLES/OUTDIR1/2.phase.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Phase example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Phase example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -Phase bls T0 bls 0.5 \
    -o EXAMPLES/OUTDIR1/3.phase.txt \
    -binlc 1 nbins 200 0 \
    -o EXAMPLES/OUTDIR1/3.phasebin.txt
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3.transit
BLS_Period_1_0               =     2.12312625
BLS_Tc_1_0                   = 53727.297046247397
BLS_SN_1_0                   =  38.39425
BLS_SR_1_0                   =   0.00237
BLS_SDE_1_0                  =   4.77204
BLS_Depth_1_0                =   0.01136
BLS_Qtran_1_0                =   0.03000
BLS_i1_1_0                   =   0.98500
BLS_i2_1_0                   =   1.01000
BLS_deltaChi2_1_0            = -24130.93833
BLS_fraconenight_1_0         =   0.42662
BLS_Npointsintransit_1_0     =   146
BLS_Ntransits_1_0            =     4
BLS_Npointsbeforetransit_1_0 =   106
BLS_Npointsaftertransit_1_0  =   120
BLS_Rednoise_1_0             =   0.00158
BLS_Whitenoise_1_0           =   0.00465
BLS_SignaltoPinknoise_1_0    =  12.94447
BLS_Period_invtransit_0      =     1.14599569
BLS_deltaChi2_invtransit_0   = -3289.67397
BLS_MeanMag_0                =  10.16740

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -Phase bls T0 bls 0.5 \
    -o EXAMPLES/OUTDIR1/3.phase.txt \
    -binlc 1 nbins 200 0 \
    -o EXAMPLES/OUTDIR1/3.phasebin.txt \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -python example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -python example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list \
             -inputlcformat t:1,mag:2,err:3 \
             -python 'b = numpy.var(mag)' \
                      invars mag outvars b outputcolumns b
EOF

cat > $goodout <<EOF
EXAMPLES/1 0.025422461711037084
EXAMPLES/2 0.0013420988067623005
EXAMPLES/3 2.3966645306408949e-05
EXAMPLES/4 4.3733138204733634e-06
EXAMPLES/5 8.2971716866526236e-06
EXAMPLES/6 4.3664615059428104e-06
EXAMPLES/7 1.216345131566495e-05
EXAMPLES/8 5.0623773543353351e-06
EXAMPLES/9 3.4861868515750583e-06
EXAMPLES/10 5.5813996936871234e-06
EOF

$VARTOOLS -l EXAMPLES/lc_list \
             -inputlcformat t:1,mag:2,err:3 \
             -python 'b = numpy.var(mag)' \
                      invars mag outvars b outputcolumns b \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -python example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -python example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 \
    -LS 0.1 100. 0.1 1 0 \
    -if 'Log10_LS_Prob_1_0<-100' \
        -Phase ls phasevar ph \
        -python 'plotlc(Name,"EXAMPLES/",t,ph,mag,LS_Period_1_0)' \
            init file EXAMPLES/plotlc.py \
    -fi
EOF

cat > $goodout <<EOF
EXAMPLES/1    77.76775250 -5710.91013    0.99392   38.81513
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308
EXAMPLES/3    18.29829471  -26.09202    0.03822   11.87999
EXAMPLES/4     0.99383709  -90.59677    0.12488   11.63276
EXAMPLES/5     7.06979568  -86.82830    0.10042   11.03518
EXAMPLES/6    22.21935786  -59.44675    0.07034    9.96198
EXAMPLES/7     0.14747089  -12.56404    0.01933    4.85468
EXAMPLES/8     0.93696087  -79.26500    0.09115    9.35161
EXAMPLES/9     7.06979568  -48.29326    0.05781   11.13720
EXAMPLES/10     0.96906857  -52.91818    0.06257    9.66926
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 \
    -LS 0.1 100. 0.1 1 0 \
    -if 'Log10_LS_Prob_1_0<-100' \
        -Phase ls phasevar ph \
        -python 'plotlc(Name,"EXAMPLES/",t,ph,mag,LS_Period_1_0)' \
            init file EXAMPLES/plotlc.py \
    -fi \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -python example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -python example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 \
    -LS 0.1 100. 0.1 1 0 \
    -Phase ls phasevar ph \
    -python \
        'for i in range(0,len(mag)):
            plotlc(Name[i],"EXAMPLES/",t[i],ph[i],mag[i],LS_Period_1_0[i])' \
        init file EXAMPLES/plotlc.py \
        process_all_lcs
EOF

cat > $goodout <<EOF
EXAMPLES/1    77.76775250 -5710.91013    0.99392   38.81513
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308
EXAMPLES/3    18.29829471  -26.09202    0.03822   11.87999
EXAMPLES/4     0.99383709  -90.59677    0.12488   11.63276
EXAMPLES/5     7.06979568  -86.82830    0.10042   11.03518
EXAMPLES/6    22.21935786  -59.44675    0.07034    9.96198
EXAMPLES/7     0.14747089  -12.56404    0.01933    4.85468
EXAMPLES/8     0.93696087  -79.26500    0.09115    9.35161
EXAMPLES/9     7.06979568  -48.29326    0.05781   11.13720
EXAMPLES/10     0.96906857  -52.91818    0.06257    9.66926
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 \
    -LS 0.1 100. 0.1 1 0 \
    -Phase ls phasevar ph \
    -python \
        'for i in range(0,len(mag)):
            plotlc(Name[i],"EXAMPLES/",t[i],ph[i],mag[i],LS_Period_1_0[i])' \
        init file EXAMPLES/plotlc.py \
        process_all_lcs \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -R example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -R example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -R 'b <- sd(mag)' invars mag outvars b outputcolumns b
EOF

cat > $goodout <<EOF
#Name R_b_0
EXAMPLES/1 0.15946976931434592
EXAMPLES/2 0.036640196913116818
EXAMPLES/3 0.0048962905656505422
EXAMPLES/4 0.0020915710522042882
EXAMPLES/5 0.002880850234933455
EXAMPLES/6 0.0020898736803245783
EXAMPLES/7 0.003488095003079855
EXAMPLES/8 0.0022502571019889705
EXAMPLES/9 0.0018673694762206033
EXAMPLES/10 0.0023627959129451301
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -R 'b <- sd(mag)' invars mag outvars b outputcolumns b \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -R example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -R example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -R 'b <- list(); for(i in 1:length(mag)) { b[[i]] <- sd(mag[[i]]); }' \
        invars mag outvars b outputcolumns b process_all_lcs
EOF

cat > $goodout <<EOF
#Name R_b_0
EXAMPLES/1 0.15946976931434592
EXAMPLES/2 0.036640196913116818
EXAMPLES/3 0.0048962905656505422
EXAMPLES/4 0.0020915710522042882
EXAMPLES/5 0.002880850234933455
EXAMPLES/6 0.0020898736803245783
EXAMPLES/7 0.003488095003079855
EXAMPLES/8 0.0022502571019889705
EXAMPLES/9 0.0018673694762206033
EXAMPLES/10 0.0023627959129451301
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -R 'b <- list(); for(i in 1:length(mag)) { b[[i]] <- sd(mag[[i]]); }' \
        invars mag outvars b outputcolumns b process_all_lcs \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -R example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -R example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -savelc \
    -binlc average binsize 0.05 taverage \
    -resample linear delt fix 0.05 \
    -R \
        'mag_ts <- ts(mag, start=1, end=length(t), frequency=1);
         arima_model <- auto.arima(mag_ts);
         mag_arima <- mag - as.vector(arima_model$residuals);' \
        init 'library(tseries); library(forecast);' \
        invars mag,t outvars mag_arima \
    -resample linear file list listcolumn 1 tcolumn 1 \
    -restorelc 1 vars mag \
    -o EXAMPLES/OUTDIR1 nameformat '%s.arimamodel' \
        columnformat t,mag,mag_arima
EOF

cat > $goodout <<EOF
#Name
EXAMPLES/1
EXAMPLES/2
EXAMPLES/3
EXAMPLES/4
EXAMPLES/5
EXAMPLES/6
EXAMPLES/7
EXAMPLES/8
EXAMPLES/9
EXAMPLES/10
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -savelc \
    -binlc average binsize 0.05 taverage \
    -resample linear delt fix 0.05 \
    -R \
        'mag_ts <- ts(mag, start=1, end=length(t), frequency=1);
         arima_model <- auto.arima(mag_ts);
         mag_arima <- mag - as.vector(arima_model$residuals);' \
        init 'library(tseries); library(forecast);' \
        invars mag,t outvars mag_arima \
    -resample linear file list listcolumn 1 tcolumn 1 \
    -restorelc 1 vars mag \
    -o EXAMPLES/OUTDIR1 nameformat '%s.arimamodel' \
        columnformat t,mag,mag_arima 2> /dev/null \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -R example 4
testnumber=$((testnumber+1))
echo "$testnumber. Testing -R example 4" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -savelc \
    -binlc average binsize 0.05 taverage \
    -resample linear delt fix 0.05 \
    -python 'lcbasename = Name.split("/")[-1]' \
        invars Name outvars lcbasename \
    -R 'mag_arima <- DoArimaFitPlot(mag, "EXAMPLES/OUTDIR1/", lcbasename)' \
        init file EXAMPLES/Rexample4.R \
        invars mag,t,lcbasename outvars mag_arima \
    -resample linear file list listcolumn 1 tcolumn 1 \
    -restorelc 1 vars mag \
    -o EXAMPLES/OUTDIR1 nameformat '%s.arimamodel' \
        columnformat t,mag,mag_arima
EOF

cat > $goodout <<EOF
#Name
EXAMPLES/1
EXAMPLES/2
EXAMPLES/3
EXAMPLES/4
EXAMPLES/5
EXAMPLES/6
EXAMPLES/7
EXAMPLES/8
EXAMPLES/9
EXAMPLES/10
EOF

$VARTOOLS -l EXAMPLES/lc_list -inputlcformat t:1,mag:2,err:3 -header \
    -savelc \
    -binlc average binsize 0.05 taverage \
    -resample linear delt fix 0.05 \
    -python 'lcbasename = Name.split("/")[-1]' \
        invars Name outvars lcbasename \
    -R 'mag_arima <- DoArimaFitPlot(mag, "EXAMPLES/OUTDIR1/", lcbasename)' \
        init file EXAMPLES/Rexample4.R \
        invars mag,t,lcbasename outvars mag_arima \
    -resample linear file list listcolumn 1 tcolumn 1 \
    -restorelc 1 vars mag \
    -o EXAMPLES/OUTDIR1 nameformat '%s.arimamodel' \
        columnformat t,mag,mag_arima 2> /dev/null \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -resample example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -resample example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -resample linear \
    -o EXAMPLES/2.resample.example1
EOF

cat > $goodout <<EOF
EXAMPLES/2
EOF

$VARTOOLS -i EXAMPLES/2 -resample linear \
    -o EXAMPLES/2.resample.example1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -resample example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -resample example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -resample splinemonotonic \
    tstart fix 53726 tstop fix 53756 Npoints fix 1000 \
    -o EXAMPLES/2.resample.example2
EOF

cat > $goodout <<EOF
EXAMPLES/2
EOF

$VARTOOLS -i EXAMPLES/2 -resample splinemonotonic \
    tstart fix 53726 tstop fix 53756 Npoints fix 1000 \
    -o EXAMPLES/2.resample.example2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -resample example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -resample example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/4 -resample linear \
    file fix EXAMPLES/8 \
    -o EXAMPLES/4.resample.example3
EOF

cat > $goodout <<EOF
EXAMPLES/4
EOF

$VARTOOLS -i EXAMPLES/4 -resample linear \
    file fix EXAMPLES/8 \
    -o EXAMPLES/4.resample.example3 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -resample example 4
testnumber=$((testnumber+1))
echo "$testnumber. Testing -resample example 4" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/1 -resample splinemonotonic \
    tstart fix 53725 tstop fix 53757 delt fix 0.001 \
    gaps percentile_sep 80 bspline nbreaks 15 order 3 \
    extrap nearest \
    -o EXAMPLES/1.resample.example4
EOF

cat > $goodout <<EOF
EXAMPLES/1
EOF

$VARTOOLS -i EXAMPLES/1 -resample splinemonotonic \
    tstart fix 53725 tstop fix 53757 delt fix 0.001 \
    gaps percentile_sep 80 bspline nbreaks 15 order 3 \
    extrap nearest \
    -o EXAMPLES/1.resample.example4 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -rescalesig example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -rescalesig example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/4 -oneline \
    -chi2 -rescalesig -chi2
EOF

cat > $goodout <<EOF
Name                 = EXAMPLES/4
Chi2_0               =      5.19874
Weighted_Mean_Mag_0  =  10.35137
SigmaRescaleFactor_1 =   0.43858
Chi2_2               =      1.00000
Weighted_Mean_Mag_2  =  10.35137

EOF

$VARTOOLS -i EXAMPLES/4 -oneline \
    -chi2 -rescalesig -chi2 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -restorelc example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -restorelc example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header -numbercolumns \
    -nobuffer -parallel 4 \
    -savelc \
    -clip 5.0 1 \
    -savelc \
    -LS 0.1 100. 0.1 3 0 clip 5. 1 \
    -aov 0.1 100. 0.1 0.01 1 0 clip 5. 1 \
    -restorelc 1 \
    -clip 10.0 1 \
    -BLS q 0.01 0.1 0.1 20. 10000 200 7 2 0 0 0 \
    -restorelc 2 \
    -changeerror \
    -autocorrelation 0. 30. 0.1 EXAMPLES/OUTDIR1/ | \
sort -k 1,1
EOF

cat > $goodout <<EOF
#1_Name 2_Nclip_1 3_LS_Period_1_3 4_Log10_LS_Prob_1_3 5_LS_Periodogram_Value_1_3 6_LS_SNR_1_3 7_LS_Period_2_3 8_Log10_LS_Prob_2_3 9_LS_Periodogram_Value_2_3 10_LS_SNR_2_3 11_LS_Period_3_3 12_Log10_LS_Prob_3_3 13_LS_Periodogram_Value_3_3 14_LS_SNR_3_3 15_Period_1_4 16_AOV_1_4 17_AOV_SNR_1_4 18_AOV_NEG_LN_FAP_1_4 19_Nclip_6 20_BLS_Period_1_7 21_BLS_Tc_1_7 22_BLS_SN_1_7 23_BLS_SR_1_7 24_BLS_SDE_1_7 25_BLS_Depth_1_7 26_BLS_Qtran_1_7 27_BLS_i1_1_7 28_BLS_i2_1_7 29_BLS_deltaChi2_1_7 30_BLS_fraconenight_1_7 31_BLS_Npointsintransit_1_7 32_BLS_Ntransits_1_7 33_BLS_Npointsbeforetransit_1_7 34_BLS_Npointsaftertransit_1_7 35_BLS_Rednoise_1_7 36_BLS_Whitenoise_1_7 37_BLS_SignaltoPinknoise_1_7 38_BLS_Period_2_7 39_BLS_Tc_2_7 40_BLS_SN_2_7 41_BLS_SR_2_7 42_BLS_SDE_2_7 43_BLS_Depth_2_7 44_BLS_Qtran_2_7 45_BLS_i1_2_7 46_BLS_i2_2_7 47_BLS_deltaChi2_2_7 48_BLS_fraconenight_2_7 49_BLS_Npointsintransit_2_7 50_BLS_Ntransits_2_7 51_BLS_Npointsbeforetransit_2_7 52_BLS_Npointsaftertransit_2_7 53_BLS_Rednoise_2_7 54_BLS_Whitenoise_2_7 55_BLS_SignaltoPinknoise_2_7 56_BLS_Period_invtransit_7 57_BLS_deltaChi2_invtransit_7 58_BLS_MeanMag_7 59_Mean_Mag_9 60_RMS_9 61_Npoints_9
EXAMPLES/1     0    77.76775250 -5710.91013    0.99392   38.81513     0.97821072 -5530.60640    0.76156   29.55922     1.01657193 -5490.04096    0.71728   27.79505    34.52470117 46218.43332 3912.55946 7221.76774     0     3.05219780 53725.708054615388  26.66040   0.11243   5.37165   0.35851   0.10000   0.12500   0.22000 -53161091.85017   0.35500   285     4   309   448   0.11822   0.11456   6.02552     1.01277747 53725.829693408894  23.40282   0.09809   4.50317   0.36748   0.10500   0.59500   0.69500 -40461972.19159   0.35470   227     4    63   268   0.10708   0.12706   6.78007    20.00000000 -23119393.58400  10.24430  10.24745   0.15944  3122
EXAMPLES/10     0     0.96906857  -52.91818    0.06257    9.66926    22.21935786  -50.53617    0.05981    9.19953     6.48064604  -30.84071    0.03729    5.36490    22.24937863  37.60833   8.30015 110.84854     0     0.37312764 53725.443504723371  19.58111   0.00040   3.77173   0.00133   0.10500   0.67000   0.77000 -412.30826   0.13440   404    18   428   397   0.00082   0.00236   5.87482     4.77975095 53727.922276796293  18.26272   0.00041   4.03736   0.00145   0.09000   0.53000   0.61500 -443.36990   0.40628   413     3   567   424   0.00056   0.00235   4.21997     0.99080932 -758.00480  10.87763  10.87781   0.00236  3974
EXAMPLES/2     0     1.23440877 -4000.59209    0.99619   45.98308     0.55252400 -3750.68873    0.70251   32.20447     0.35510389 -2989.13043    0.24101   10.55229     1.23583047 9274.25316 654.12320 4979.79170     0     4.94437027 53725.45822129061  29.36340   0.02676   6.83057   0.06573   0.10500   0.00500   0.10500 -3122684.45271   0.24901   871     6    26   107   0.01978   0.02414   8.09875     0.54996672 53725.455777945892  17.41964   0.01592   3.48461   0.05536   0.10500   0.46000   0.56000 -1105077.99512   0.20882   340    13   336   354   0.03072   0.03234   6.36335     5.22727867 -2033854.28019  10.11178  10.11802   0.03663  3313
EXAMPLES/3     2    18.29829471  -27.22364    0.03970   12.17097     1.14786351  -23.40687    0.03457   10.48313     1.05806466  -20.65933    0.03088    9.27350    17.56461059  35.43692  10.52015 103.28794     0    16.40794224 53737.602936245486  34.21975   0.00085   5.49747   0.00246   0.10500   0.70500   0.80500 -3094.85163   0.43976   398     2   165   211   0.00080   0.00456   4.03820     0.94160522 53726.019010685653  30.41691   0.00074   4.31994   0.00264   0.10500   0.84500   0.94500 -2364.56373   0.33407   310     8   360   221   0.00124   0.00458   5.18629    15.40203327 -2404.93187  10.16684  10.16674   0.00486  3415
EXAMPLES/4     6     0.99383709  -84.73842    0.11774   12.31519     1.16943989  -77.73898    0.10777   11.20711     0.93414718  -73.54166    0.10184   10.54794    34.70790113  92.61914  17.51651 276.74730     0     2.32488927 53726.812966932586  30.95354   0.00093   4.33228   0.00569   0.05000   0.68000   0.72500 -2977.65425   1.00000    61     1    98     8   0.00071   0.00201   7.53376     1.98505107 53725.580855469459  30.25312   0.00092   4.22373   0.00651   0.04000   0.18500   0.22000 -2870.35671   0.99585    50     2   253     8   0.00076   0.00202  10.69618    13.53502538 -934.10617  10.35137  10.35141   0.00204  3221
EXAMPLES/5     1     7.06979568  -86.77716    0.10039   11.00843     0.87625637  -73.24175    0.08453    9.12747     1.01990495  -51.62791    0.05972    6.18553     8.37612050  71.69357  10.25483 217.96768     0    20.00000000 53745.073920000003  18.12676   0.00064   4.90228   0.00173   0.10000   0.94500   1.04000 -1632.92132   0.43363   698     2   298   583   0.00073   0.00276   3.29551     0.87900978 53725.929868414547  16.45821   0.00056   3.95272   0.00180   0.10000   0.81000   0.90500 -1254.84860   0.20057   432     9   233   439   0.00113   0.00278   4.51109    20.00000000 -2993.85612  10.43932  10.43962   0.00287  3902
EXAMPLES/6     1    22.21935786  -59.61922    0.07054    9.98686     0.96009571  -58.05122    0.06871    9.70196     0.48987561  -30.86340    0.03740    4.84451    22.85589452  46.00325   9.33718 137.68537     0     0.37298915 53725.448999501263  21.62511   0.00039   3.90357   0.00131   0.10500   0.68500   0.78500 -549.87354   0.15460   394    18   423   393   0.00081   0.00204   6.03064     2.86102607 53727.984878110394  20.09105   0.00040   4.04948   0.00142   0.10500   0.93000   1.03000 -573.18316   0.47471   412     5   392   608   0.00054   0.00204   5.46205     1.92423528 -802.58344  10.52748  10.52761   0.00208  3932
EXAMPLES/7     1     0.14747089  -12.46647    0.01922    4.80537     0.12327234  -10.31697    0.01649    3.96906     0.68505751   -9.94923    0.01602    3.82622     1.80654114  19.70992   5.85501  52.63608     0     3.63778582 53726.552674147853  34.15570   0.00052   4.92465   0.00409   0.03500   0.36000   0.39000 -916.31144   0.46930   107     3   229    87   0.00082   0.00330   7.13566     0.37591921 53725.362670617018  30.73327   0.00046   3.80264   0.00337   0.01500   0.48000   0.49000 -710.54027   0.35387    66    13    78    64   0.00140   0.00331   5.98639     3.45042962 -1325.03039  10.56951  10.56966   0.00348  3625
EXAMPLES/8     0     0.93696087  -79.26500    0.09115    9.35161    16.37215842  -77.78479    0.08943    9.16090     1.11896047  -61.96259    0.07120    7.14271    12.29039040 129.90291  17.81185 389.85231     0     3.73236282 53725.425854490481  18.73923   0.00057   4.91213   0.00208   0.10500   0.01500   0.11500 -1101.88000   0.32552   519     5   195   397   0.00095   0.00215   4.79817     0.53079447 53725.602536531653  12.08756   0.00037   2.39737   0.00115   0.10500   0.75500   0.85500 -455.24278   0.24208   425    11   371   452   0.00120   0.00219   3.05577    13.71981339 -2076.09183  10.61132  10.61152   0.00225  3957
EXAMPLES/9     0     7.06979568  -48.29326    0.05781   11.13720     0.87625637  -42.47599    0.05105    9.73682     0.76430224  -25.04394    0.03107    5.59685     6.97310721  37.95931  10.42873 111.95866     0     7.48568220 53730.095756047165  28.05210   0.00039   5.83543   0.00122   0.08500   0.61500   0.69500 -449.11329   0.37314   481     3   239   397   0.00041   0.00184   4.85598     0.87594502 53725.920663129713  23.60989   0.00033   4.36861   0.00142   0.09500   0.80500   0.89500 -316.76326   0.44009   240     7   241   418   0.00047   0.00186   6.59994     3.40368315 -493.75117  10.73129  10.73139   0.00187  3954
EOF

$VARTOOLS -l EXAMPLES/lc_list -header -numbercolumns \
    -nobuffer -parallel 4 \
    -savelc \
    -clip 5.0 1 \
    -savelc \
    -LS 0.1 100. 0.1 3 0 clip 5. 1 \
    -aov 0.1 100. 0.1 0.01 1 0 clip 5. 1 \
    -restorelc 1 \
    -clip 10.0 1 \
    -BLS q 0.01 0.1 0.1 20. 10000 200 7 2 0 0 0 \
    -restorelc 2 \
    -changeerror \
    -autocorrelation 0. 30. 0.1 EXAMPLES/OUTDIR1/ | \
sort -k 1,1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -restricttimes example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -restricttimes example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 -stats t min,max \
             -restricttimes JDrange 53740 53750 \
             -stats t min,max -oneline
EOF

cat > $goodout <<EOF
Name                  = EXAMPLES/3
STATS_t_MIN_0         = 53725.173920000001
STATS_t_MAX_0         = 53756.281021000003
RestrictTimes_MinJD_1 = 53740
RestrictTimes_MaxJD_1 = 53750
STATS_t_MIN_2         = 53740.336210000001
STATS_t_MAX_2         = 53745.478681000001

EOF

$VARTOOLS -i EXAMPLES/3 -stats t min,max \
             -restricttimes JDrange 53740 53750 \
             -stats t min,max -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -restricttimes example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -restricttimes example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 -stats mag min,max \
             -restricttimes expr '(mag>10.16311)&&(mag<10.17027)' \
             -stats mag min,max -oneline
EOF

cat > $goodout <<EOF
Name            = EXAMPLES/3
STATS_mag_MIN_0 = 10.141400000000001
STATS_mag_MAX_0 = 10.1921
STATS_mag_MIN_2 = 10.163119999999999
STATS_mag_MAX_2 = 10.170260000000001

EOF

$VARTOOLS -i EXAMPLES/3 -stats mag min,max \
             -restricttimes expr '(mag>10.16311)&&(mag<10.17027)' \
             -stats mag min,max -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -restricttimes example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -restricttimes example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 -stats mag pct20.0,pct80.0 \
             -restricttimes expr \
               '(mag>STATS_mag_PCT20_00_0)&&(mag<STATS_mag_PCT80_00_0)' \
             -stats mag min,max -oneline
EOF

cat > $goodout <<EOF
Name                 = EXAMPLES/3
STATS_mag_PCT20.00_0 = 10.16311
STATS_mag_PCT80.00_0 = 10.17027
STATS_mag_MIN_2      = 10.163119999999999
STATS_mag_MAX_2      = 10.170260000000001

EOF

$VARTOOLS -i EXAMPLES/3 -stats mag pct20.0,pct80.0 \
             -restricttimes expr \
               '(mag>STATS_mag_PCT20_00_0)&&(mag<STATS_mag_PCT80_00_0)' \
             -stats mag min,max -oneline \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -restricttimes example 4
testnumber=$((testnumber+1))
echo "$testnumber. Testing -restricttimes example 4" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline \
             -BLS q 0.01 0.1 0.1 20.0 100000 200 0 1 \
                  0 0 0 fittrap nobinnedrms \
             -expr 'minph=0.5-BLS_Qtran_1_0/2.0' \
             -expr 'maxph=0.5+BLS_Qtran_1_0/2.0' \
             -expr 'ph=t' \
             -changevariable t ph \
             -Phase bls T0 bls 0.5 \
             -restricttimes exclude JDrangebylc expr minph expr maxph \
             -o EXAMPLES/3.cliptransit columnformat t,mag,err,ph
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3.transit
BLS_Period_1_0               =     2.12319314
BLS_Tc_1_0                   = 53727.297609654204
BLS_SN_1_0                   =   7.21628
BLS_SR_1_0                   =   0.00238
BLS_SDE_1_0                  =   6.31221
BLS_Depth_1_0                =   0.01225
BLS_Qtran_1_0                =   0.04041
BLS_Qingress_1_0             =   0.26351
BLS_OOTmag_1_0               =  10.16692
BLS_i1_1_0                   =   0.98003
BLS_i2_1_0                   =   1.02044
BLS_deltaChi2_1_0            = -24208.38967
BLS_fraconenight_1_0         =   0.42879
BLS_Npointsintransit_1_0     =   180
BLS_Ntransits_1_0            =     4
BLS_Npointsbeforetransit_1_0 =   142
BLS_Npointsaftertransit_1_0  =   163
BLS_Rednoise_1_0             =   0.00148
BLS_Whitenoise_1_0           =   0.00464
BLS_SignaltoPinknoise_1_0    =  14.96273
BLS_Period_invtransit_0      =     1.14590298
BLS_deltaChi2_invtransit_0   = -3262.95028
BLS_MeanMag_0                =  10.16740
RestrictTimes_MinJD_6        = 0.47979532860751506
RestrictTimes_MaxJD_6        = 0.52020467139248494

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline \
             -BLS q 0.01 0.1 0.1 20.0 100000 200 0 1 \
                  0 0 0 fittrap nobinnedrms \
             -expr 'minph=0.5-BLS_Qtran_1_0/2.0' \
             -expr 'maxph=0.5+BLS_Qtran_1_0/2.0' \
             -expr 'ph=t' \
             -changevariable t ph \
             -Phase bls T0 bls 0.5 \
             -restricttimes exclude JDrangebylc expr minph expr maxph \
             -o EXAMPLES/3.cliptransit columnformat t,mag,err,ph \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -rms example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -rms example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -rms
EOF

cat > $goodout <<EOF
#Name Mean_Mag_0 RMS_0 Expected_RMS_0 Npoints_0
EXAMPLES/1  10.24745   0.15944   0.00101  3122
EXAMPLES/2  10.11802   0.03663   0.00102  3313
EXAMPLES/3  10.16674   0.00490   0.00104  3417
EXAMPLES/4  10.35142   0.00209   0.00114  3227
EXAMPLES/5  10.43962   0.00288   0.00114  3903
EXAMPLES/6  10.52762   0.00209   0.00121  3933
EXAMPLES/7  10.56966   0.00349   0.00116  3626
EXAMPLES/8  10.61152   0.00225   0.00125  3957
EXAMPLES/9  10.73139   0.00187   0.00133  3954
EXAMPLES/10  10.87781   0.00236   0.00143  3974
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -rmsbin example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -rmsbin example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -header -l EXAMPLES/lc_list \
    -rmsbin 5 5.0 10.0 60.0 1440 14400
EOF

cat > $goodout <<EOF
#Name RMSBin_5.0_0 Expected_RMS_Bin_5.0_0 RMSBin_10.0_0 Expected_RMS_Bin_10.0_0 RMSBin_60.0_0 Expected_RMS_Bin_60.0_0 RMSBin_1440.0_0 Expected_RMS_Bin_1440.0_0 RMSBin_14400.0_0 Expected_RMS_Bin_14400.0_0
EXAMPLES/1   0.15943   0.00048   0.15944   0.00035   0.15947   0.00016   0.15879   0.00007   0.13152   0.00003
EXAMPLES/2   0.03659   0.00047   0.03659   0.00035   0.03649   0.00016   0.02723   0.00006   0.00378   0.00003
EXAMPLES/3   0.00292   0.00048   0.00255   0.00035   0.00180   0.00016   0.00125   0.00006   0.00062   0.00003
EXAMPLES/4   0.00146   0.00053   0.00135   0.00040   0.00113   0.00018   0.00092   0.00007   0.00040   0.00003
EXAMPLES/5   0.00180   0.00051   0.00162   0.00038   0.00135   0.00017   0.00093   0.00007   0.00057   0.00003
EXAMPLES/6   0.00130   0.00054   0.00117   0.00040   0.00090   0.00018   0.00059   0.00007   0.00025   0.00003
EXAMPLES/7   0.00208   0.00051   0.00180   0.00038   0.00124   0.00018   0.00047   0.00007   0.00011   0.00003
EXAMPLES/8   0.00151   0.00056   0.00142   0.00041   0.00130   0.00019   0.00096   0.00007   0.00033   0.00003
EXAMPLES/9   0.00105   0.00060   0.00090   0.00044   0.00068   0.00020   0.00047   0.00008   0.00021   0.00003
EXAMPLES/10   0.00139   0.00064   0.00123   0.00047   0.00092   0.00021   0.00065   0.00008   0.00030   0.00003
EOF

$VARTOOLS -header -l EXAMPLES/lc_list \
    -rmsbin 5 5.0 10.0 60.0 1440 14400 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -SoftenedTransit example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -SoftenedTransit example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -SoftenedTransit bls 1 1 1 1 1 0 1 EXAMPLES/OUTDIR1 0
EOF

cat > $goodout <<EOF
Name                         = EXAMPLES/3.transit
BLS_Period_1_0               =     2.12312625
BLS_Tc_1_0                   = 53727.297046247397
BLS_SN_1_0                   =  38.39425
BLS_SR_1_0                   =   0.00237
BLS_SDE_1_0                  =   4.77204
BLS_Depth_1_0                =   0.01136
BLS_Qtran_1_0                =   0.03000
BLS_i1_1_0                   =   0.98500
BLS_i2_1_0                   =   1.01000
BLS_deltaChi2_1_0            = -24130.93833
BLS_fraconenight_1_0         =   0.42662
BLS_Npointsintransit_1_0     =   146
BLS_Ntransits_1_0            =     4
BLS_Npointsbeforetransit_1_0 =   106
BLS_Npointsaftertransit_1_0  =   120
BLS_Rednoise_1_0             =   0.00158
BLS_Whitenoise_1_0           =   0.00465
BLS_SignaltoPinknoise_1_0    =  12.94447
BLS_Period_invtransit_0      =     1.14599569
BLS_deltaChi2_invtransit_0   = -3289.67397
BLS_MeanMag_0                =  10.16740
SoftenedTransit_Period_1     =     2.12322112
SoftenedTransit_T0_1         = 53727.29783160
SoftenedTransit_eta_1        =     0.06171206
SoftenedTransit_cval_1       =   -10.87159958
SoftenedTransit_delta_1      =    -0.01206461
SoftenedTransit_mconst_1     =    10.16686817
SoftenedTransit_chi2perdof_1 =    27.04335183

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline \
    -BLS q 0.01 0.1 0.5 5.0 20000 200 7 1 0 0 0 \
    -SoftenedTransit bls 1 1 1 1 1 0 1 EXAMPLES/OUTDIR1 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -Starspot example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Starspot example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.starspot -oneline \
    -aov Nbin 20 0.1 10. 0.1 0.01 5 0 \
    -Starspot aov 0.0298 0.08745 20. 85. 30. 0. -1 \
        1 0 0 1 1 1 1 1 0 1 EXAMPLES/OUTDIR1/
EOF

cat > $goodout <<EOF
Name                   = EXAMPLES/3.starspot
Period_1_0             =     3.07960303
AOV_1_0                = 2861.35783
AOV_SNR_1_0            = 605.83431
AOV_NEG_LN_FAP_1_0     = 4755.85353
Period_2_0             =     3.08383230
AOV_2_0                = 2559.76138
AOV_SNR_2_0            = 541.88234
AOV_NEG_LN_FAP_2_0     = 4578.45788
Period_3_0             =     3.10356260
AOV_3_0                = 2165.11113
AOV_SNR_3_0            = 458.19878
AOV_NEG_LN_FAP_3_0     = 4314.25066
Period_4_0             =     6.36005672
AOV_4_0                = 1514.99364
AOV_SNR_4_0            = 320.34471
AOV_NEG_LN_FAP_4_0     = 3762.76328
Period_5_0             =     3.19393583
AOV_5_0                = 1026.91829
AOV_SNR_5_0            = 216.85084
AOV_NEG_LN_FAP_5_0     = 3185.86267
Starspot_Period_1      =     3.12218969
Starspot_a_1           =   0.02980
Starspot_b_1           =   0.08745
Starspot_alpha_1       =  22.51312
Starspot_inclination_1 =  69.03963
Starspot_chi_1         =  30.00411
Starspot_psi0_1        =   0.00000
Starspot_mconst_1      =  10.16641
Starspot_chi2perdof_1  =  26.58796

EOF

$VARTOOLS -i EXAMPLES/3.starspot -oneline \
    -aov Nbin 20 0.1 10. 0.1 0.01 5 0 \
    -Starspot aov 0.0298 0.08745 20. 85. 30. 0. -1 \
        1 0 0 1 1 1 1 1 0 1 EXAMPLES/OUTDIR1/ \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -stats example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -stats example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3 \
    -oneline \
    -expr 'mag2=mag+0.01*gauss()' \
    -stats mag,mag2 \
        mean,weightedmean,median,stddev,meddev,medmeddev,MAD,kurtosis,skewness,pct10,pct20,pct80,pct90,max,min,sum
EOF

cat > $goodout <<EOF
Name                      = EXAMPLES/3
STATS_mag_MEAN_1          = 10.166743412350014
STATS_mag_WEIGHTEDMEAN_1  = 10.166840511593556
STATS_mag_MEDIAN_1        = 10.16667
STATS_mag_STDDEV_1        = 0.0048962905656505422
STATS_mag_MEDDEV_1        = 0.0048968410484820264
STATS_mag_MEDMEDDEV_1     = 0.0028399999999990655
STATS_mag_MAD_1           = 0.0042117199999986143
STATS_mag_KURTOSIS_1      = 4.9831502545166657
STATS_mag_SKEWNESS_1      = 0.14038264034605824
STATS_mag_PCT10.00_1      = 10.160911997073457
STATS_mag_PCT20.00_1      = 10.16311
STATS_mag_PCT80.00_1      = 10.17027
STATS_mag_PCT90.00_1      = 10.172283998536729
STATS_mag_MAX_1           = 10.1921
STATS_mag_MIN_1           = 10.141400000000001
STATS_mag_SUM_1           = 34739.762240000091
STATS_mag2_MEAN_1         = 10.166882723132543
STATS_mag2_WEIGHTEDMEAN_1 = 10.166911774719013
STATS_mag2_MEDIAN_1       = 10.166930994622186
STATS_mag2_STDDEV_1       = 0.011231063371529723
STATS_mag2_MEDDEV_1       = 0.01123116713766443
STATS_mag2_MEDMEDDEV_1    = 0.0076167519498877567
STATS_mag2_MAD_1          = 0.011295643141683544
STATS_mag2_KURTOSIS_1     = 2.9418281705218856
STATS_mag2_SKEWNESS_1     = 0.001194929476051031
STATS_mag2_PCT10.00_1     = 10.152328371334622
STATS_mag2_PCT20.00_1     = 10.157470019145888
STATS_mag2_PCT80.00_1     = 10.176434258298739
STATS_mag2_PCT90.00_1     = 10.18130759497164
STATS_mag2_MAX_1          = 10.208880822707791
STATS_mag2_MIN_1          = 10.129160734154709
STATS_mag2_SUM_1          = 34740.238264943939

EOF

$VARTOOLS -i EXAMPLES/3 \
    -oneline \
    -expr 'mag2=mag+0.01*gauss()' \
    -stats mag,mag2 \
        mean,weightedmean,median,stddev,meddev,medmeddev,MAD,kurtosis,skewness,pct10,pct20,pct80,pct90,max,min,sum \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -SYSREM example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -SYSREM example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/trendlist_tfa -header \
    -rms \
    -SYSREM 2 1 EXAMPLES/3 5. 5. 8. 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1/sysrem.trends 1 \
    -rms
EOF

cat > $goodout <<EOF
#Name Mean_Mag_0 RMS_0 Expected_RMS_0 Npoints_0 SYSREM_MeanMag_1 SYSREM_Trend_0_Coeff_1 SYSREM_Trend_1_Coeff_1 SYSREM_Trend_2_Coeff_1 SYSREM_RMS_1 Mean_Mag_2 RMS_2 Expected_RMS_2 Npoints_2
EXAMPLES/4  10.35142   0.00209   0.00114  3227  10.35130  -0.83218  -0.86967  -0.03662   0.00087  10.35137   0.00116   0.00114  3227
EXAMPLES/5  10.43962   0.00288   0.00114  3903  10.43976  -0.03154  -0.05758  -0.02459   0.00177  10.43962   0.00197   0.00114  3903
EXAMPLES/6  10.52762   0.00209   0.00121  3933  10.52774   0.28190   0.30516   0.02490   0.00104  10.52762   0.00115   0.00121  3933
EXAMPLES/7  10.56966   0.00349   0.00116  3626  10.56988   0.14423   0.11560  -0.02852   0.00239  10.56969   0.00254   0.00116  3626
EXAMPLES/8  10.61152   0.00225   0.00125  3957  10.61160   0.01083   0.00955   0.00017   0.00178  10.61152   0.00181   0.00125  3957
EXAMPLES/9  10.73139   0.00187   0.00133  3954  10.73148   0.14601   0.13900  -0.00614   0.00124  10.73139   0.00142   0.00133  3954
EXAMPLES/10  10.87781   0.00236   0.00143  3974  10.87792   0.23422   0.25903   0.02672   0.00105  10.87781   0.00120   0.00143  3974
EOF

$VARTOOLS -l EXAMPLES/trendlist_tfa -header \
    -rms \
    -SYSREM 2 1 EXAMPLES/3 5. 5. 8. 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1/sysrem.trends 1 \
    -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/3.transit
Mean_Mag_0     =  10.16727
RMS_0          =   0.00542
Expected_RMS_0 =   0.00104
Npoints_0      =  3417
TFA_MeanMag_1  =  10.16714
TFA_RMS_1      =   0.00471

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA refmag (reset mean of corrected LC)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA refmag" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 refmag 12.0
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/3.transit
Mean_Mag_0     =  10.16727
RMS_0          =   0.00542
Expected_RMS_0 =   0.00104
Npoints_0      =  3417
TFA_MeanMag_1  =  12.00000
TFA_RMS_1      =   0.00471

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 refmag 12.0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA refmag usemedian (reset median of corrected LC)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA refmag usemedian" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 refmag 12.0 usemedian \
    -stats mag median
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/3.transit
Mean_Mag_0         =  10.16727
RMS_0              =   0.00542
Expected_RMS_0     =   0.00104
Npoints_0          =  3417
TFA_MeanMag_1      =  12.00031
TFA_RMS_1          =   0.00471
STATS_mag_MEDIAN_2 = 12

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 refmag 12.0 usemedian \
    -stats mag median \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA_SR refmag usemedian (reset median of corrected LC)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA_SR refmag usemedian" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 \
        0 0.001 100 harm 0 0 period fix 1.2345 refmag 12.0 usemedian \
    -stats mag median
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/3.transit
Mean_Mag_0         =  10.16727
RMS_0              =   0.00542
Expected_RMS_0     =   0.00104
Npoints_0          =  3417
TFA_SR_MeanMag_1   =  12.00030
TFA_SR_RMS_1       =   0.00471
STATS_mag_MEDIAN_2 = 12

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa -oneline -rms \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 1 0 0 \
        0 0.001 100 harm 0 0 period fix 1.2345 refmag 12.0 usemedian \
    -stats mag median \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA_SR example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA_SR example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa_sr_harm -oneline -rms \
    -LS 0.1 10. 0.1 1 0 \
    -savelc \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 harm 0 0 period ls \
    -o EXAMPLES/OUTDIR1 nameformat 2.test_tfa_sr_harm \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 
EOF

cat > $goodout <<EOF
Name                                  = EXAMPLES/2
Mean_Mag_0                            =  10.11802
RMS_0                                 =   0.03663
Expected_RMS_0                        =   0.00102
Npoints_0                             =  3313
LS_Period_1_1                         =     1.23440877
Log10_LS_Prob_1_1                     = -4000.59209
LS_Periodogram_Value_1_1              =    0.99619
LS_SNR_1_1                            =   45.98308
Killharm_Mean_Mag_3                   =  10.12217
Killharm_Period_1_3                   =     1.23440877
Killharm_Per1_Fundamental_Sincoeff_3  =   0.05008
Killharm_Per1_Fundamental_Coscoeff_3  =  -0.00222
Killharm_Per1_Amplitude_3             =   0.10026
Mean_Mag_4                            =  10.11176
RMS_4                                 =   0.00231
Expected_RMS_4                        =   0.00102
Npoints_4                             =  3313
TFA_MeanMag_6                         =  10.11766
TFA_RMS_6                             =   0.03555
Killharm_Mean_Mag_7                   =  10.12211
Killharm_Period_1_7                   =     1.23440877
Killharm_Per1_Fundamental_Sincoeff_7  =   0.04802
Killharm_Per1_Fundamental_Coscoeff_7  =  -0.00268
Killharm_Per1_Amplitude_7             =   0.09620
Mean_Mag_8                            =  10.11169
RMS_8                                 =   0.00725
Expected_RMS_8                        =   0.00102
Npoints_8                             =  3313
TFA_SR_MeanMag_10                     =  10.11788
TFA_SR_RMS_10                         =   0.03642
Killharm_Mean_Mag_12                  =  10.12210
Killharm_Period_1_12                  =     1.23440877
Killharm_Per1_Fundamental_Sincoeff_12 =   0.04986
Killharm_Per1_Fundamental_Coscoeff_12 =  -0.00237
Killharm_Per1_Amplitude_12            =   0.09984
Mean_Mag_13                           =  10.11166
RMS_13                                =   0.00210
Expected_RMS_13                       =   0.00102
Npoints_13                            =  3313

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa_sr_harm -oneline -rms \
    -LS 0.1 10. 0.1 1 0 \
    -savelc \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 harm 0 0 period ls \
    -o EXAMPLES/OUTDIR1 nameformat 2.test_tfa_sr_harm \
    -Killharm ls 0 0 0 \
    -rms -restorelc 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA_SR example 2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA_SR example 2" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa_sr_bin -oneline -rms \
    -aov Nbin 20 0.1 10. 0.1 0.01 1 0 \
    -savelc \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 bin 100 period aov \
    -o EXAMPLES/OUTDIR1 nameformat %s.test_tfa_sr_bin \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1 
EOF

cat > $goodout <<EOF
Name                                  = EXAMPLES/2
Mean_Mag_0                            =  10.11802
RMS_0                                 =   0.03663
Expected_RMS_0                        =   0.00102
Npoints_0                             =  3313
Period_1_1                            =     1.23583047
AOV_1_1                               = 18330.55450
AOV_SNR_1_1                           = 3093.61938
AOV_NEG_LN_FAP_1_1                    = 7633.23914
Killharm_Mean_Mag_3                   =  10.12175
Killharm_Period_1_3                   =     1.23583047
Killharm_Per1_Fundamental_Sincoeff_3  =   0.04514
Killharm_Per1_Fundamental_Coscoeff_3  =   0.02155
Killharm_Per1_Harm_2_Sincoeff_3       =   0.00033
Killharm_Per1_Harm_2_Coscoeff_3       =   0.00006
Killharm_Per1_Harm_3_Sincoeff_3       =   0.00017
Killharm_Per1_Harm_3_Coscoeff_3       =   0.00007
Killharm_Per1_Harm_4_Sincoeff_3       =   0.00015
Killharm_Per1_Harm_4_Coscoeff_3       =  -0.00015
Killharm_Per1_Harm_5_Sincoeff_3       =   0.00012
Killharm_Per1_Harm_5_Coscoeff_3       =   0.00023
Killharm_Per1_Harm_6_Sincoeff_3       =  -0.00011
Killharm_Per1_Harm_6_Coscoeff_3       =  -0.00006
Killharm_Per1_Amplitude_3             =   0.10012
Mean_Mag_4                            =  10.11187
RMS_4                                 =   0.00200
Expected_RMS_4                        =   0.00102
Npoints_4                             =  3313
TFA_MeanMag_6                         =  10.11766
TFA_RMS_6                             =   0.03555
Killharm_Mean_Mag_7                   =  10.12162
Killharm_Period_1_7                   =     1.23583047
Killharm_Per1_Fundamental_Sincoeff_7  =   0.04303
Killharm_Per1_Fundamental_Coscoeff_7  =   0.02062
Killharm_Per1_Harm_2_Sincoeff_7       =   0.00119
Killharm_Per1_Harm_2_Coscoeff_7       =   0.00122
Killharm_Per1_Harm_3_Sincoeff_7       =   0.00029
Killharm_Per1_Harm_3_Coscoeff_7       =  -0.00134
Killharm_Per1_Harm_4_Sincoeff_7       =  -0.00144
Killharm_Per1_Harm_4_Coscoeff_7       =  -0.00052
Killharm_Per1_Harm_5_Sincoeff_7       =   0.00032
Killharm_Per1_Harm_5_Coscoeff_7       =  -0.00036
Killharm_Per1_Harm_6_Sincoeff_7       =  -0.00006
Killharm_Per1_Harm_6_Coscoeff_7       =  -0.00079
Killharm_Per1_Amplitude_7             =   0.09712
Mean_Mag_8                            =  10.11188
RMS_8                                 =   0.00723
Expected_RMS_8                        =   0.00102
Npoints_8                             =  3313
TFA_SR_MeanMag_10                     =  10.11796
TFA_SR_RMS_10                         =   0.03655
Killharm_Mean_Mag_12                  =  10.12173
Killharm_Period_1_12                  =     1.23583047
Killharm_Per1_Fundamental_Sincoeff_12 =   0.04509
Killharm_Per1_Fundamental_Coscoeff_12 =   0.02147
Killharm_Per1_Harm_2_Sincoeff_12      =   0.00034
Killharm_Per1_Harm_2_Coscoeff_12      =   0.00010
Killharm_Per1_Harm_3_Sincoeff_12      =   0.00017
Killharm_Per1_Harm_3_Coscoeff_12      =  -0.00001
Killharm_Per1_Harm_4_Sincoeff_12      =   0.00005
Killharm_Per1_Harm_4_Coscoeff_12      =  -0.00017
Killharm_Per1_Harm_5_Sincoeff_12      =   0.00009
Killharm_Per1_Harm_5_Coscoeff_12      =   0.00014
Killharm_Per1_Harm_6_Sincoeff_12      =  -0.00012
Killharm_Per1_Harm_6_Coscoeff_12      =  -0.00007
Killharm_Per1_Amplitude_12            =   0.09998
Mean_Mag_13                           =  10.11183
RMS_13                                =   0.00183
Expected_RMS_13                       =   0.00102
Npoints_13                            =  3313

Name                                  = EXAMPLES/3.starspot
Mean_Mag_0                            =  10.18727
RMS_0                                 =   0.02402
Expected_RMS_0                        =   0.00104
Npoints_0                             =  3417
Period_1_1                            =     3.07960303
AOV_1_1                               = 2861.35783
AOV_SNR_1_1                           = 605.83431
AOV_NEG_LN_FAP_1_1                    = 4755.85353
Killharm_Mean_Mag_3                   =  10.18395
Killharm_Period_1_3                   =     3.07960303
Killharm_Per1_Fundamental_Sincoeff_3  =  -0.01015
Killharm_Per1_Fundamental_Coscoeff_3  =  -0.02571
Killharm_Per1_Harm_2_Sincoeff_3       =   0.00906
Killharm_Per1_Harm_2_Coscoeff_3       =   0.01009
Killharm_Per1_Harm_3_Sincoeff_3       =  -0.00185
Killharm_Per1_Harm_3_Coscoeff_3       =  -0.00049
Killharm_Per1_Harm_4_Sincoeff_3       =  -0.00401
Killharm_Per1_Harm_4_Coscoeff_3       =   0.00008
Killharm_Per1_Harm_5_Sincoeff_3       =   0.00318
Killharm_Per1_Harm_5_Coscoeff_3       =  -0.00045
Killharm_Per1_Harm_6_Sincoeff_3       =  -0.00149
Killharm_Per1_Harm_6_Coscoeff_3       =  -0.00022
Killharm_Per1_Amplitude_3             =   0.05709
Mean_Mag_4                            =  10.18396
RMS_4                                 =   0.00526
Expected_RMS_4                        =   0.00104
Npoints_4                             =  3417
TFA_MeanMag_6                         =  10.18678
TFA_RMS_6                             =   0.02225
Killharm_Mean_Mag_7                   =  10.18344
Killharm_Period_1_7                   =     3.07960303
Killharm_Per1_Fundamental_Sincoeff_7  =  -0.01043
Killharm_Per1_Fundamental_Coscoeff_7  =  -0.02290
Killharm_Per1_Harm_2_Sincoeff_7       =   0.00982
Killharm_Per1_Harm_2_Coscoeff_7       =   0.00950
Killharm_Per1_Harm_3_Sincoeff_7       =  -0.00044
Killharm_Per1_Harm_3_Coscoeff_7       =  -0.00123
Killharm_Per1_Harm_4_Sincoeff_7       =  -0.00238
Killharm_Per1_Harm_4_Coscoeff_7       =   0.00067
Killharm_Per1_Harm_5_Sincoeff_7       =   0.00269
Killharm_Per1_Harm_5_Coscoeff_7       =  -0.00121
Killharm_Per1_Harm_6_Sincoeff_7       =  -0.00152
Killharm_Per1_Harm_6_Coscoeff_7       =  -0.00013
Killharm_Per1_Amplitude_7             =   0.05327
Mean_Mag_8                            =  10.18380
RMS_8                                 =   0.00805
Expected_RMS_8                        =   0.00104
Npoints_8                             =  3417
TFA_SR_MeanMag_10                     =  10.18717
TFA_SR_RMS_10                         =   0.02379
Killharm_Mean_Mag_12                  =  10.18425
Killharm_Period_1_12                  =     3.07960303
Killharm_Per1_Fundamental_Sincoeff_12 =  -0.00973
Killharm_Per1_Fundamental_Coscoeff_12 =  -0.02591
Killharm_Per1_Harm_2_Sincoeff_12      =   0.00864
Killharm_Per1_Harm_2_Coscoeff_12      =   0.00976
Killharm_Per1_Harm_3_Sincoeff_12      =  -0.00198
Killharm_Per1_Harm_3_Coscoeff_12      =   0.00004
Killharm_Per1_Harm_4_Sincoeff_12      =  -0.00381
Killharm_Per1_Harm_4_Coscoeff_12      =  -0.00022
Killharm_Per1_Harm_5_Sincoeff_12      =   0.00297
Killharm_Per1_Harm_5_Coscoeff_12      =  -0.00065
Killharm_Per1_Harm_6_Sincoeff_12      =  -0.00139
Killharm_Per1_Harm_6_Coscoeff_12      =  -0.00004
Killharm_Per1_Amplitude_12            =   0.05705
Mean_Mag_13                           =  10.18388
RMS_13                                =   0.00449
Expected_RMS_13                       =   0.00104
Npoints_13                            =  3417

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa_sr_bin -oneline -rms \
    -aov Nbin 20 0.1 10. 0.1 0.01 1 0 \
    -savelc \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 bin 100 period aov \
    -o EXAMPLES/OUTDIR1 nameformat %s.test_tfa_sr_bin \
    -Killharm aov 5 0 0 \
    -rms -restorelc 1  \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -TFA_SR example 3
testnumber=$((testnumber+1))
echo "$testnumber. Testing -TFA_SR example 3" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_tfa_sr_decorr -oneline -rms \
    -savelc \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa \
        decorr 0 1 1 2 \
        25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 bin 100 \
    -o EXAMPLES/OUTDIR1 nameformat %s.test_tfa_sr_decorr \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/1
Mean_Mag_0                  =  10.24745
RMS_0                       =   0.15944
Expected_RMS_0              =   0.00101
Npoints_0                   =  3122
Decorr_constant_term_2      =     10.0830375984825
Decorr_constant_term_err_2  =      0.0000325849746
LCColumn_1_coeff_1_2        =      0.0097933162509
LCColumn_1_coeff_err_1_2    =      0.0000059117875
LCColumn_1_coeff_2_2        =      0.0002554062775
LCColumn_1_coeff_err_2_2    =      0.0000001956124
Decorr_chi2_2               =      6.68601
Mean_Mag_3                  =  10.24728
RMS_3                       =   0.00211
Expected_RMS_3              =   0.00101
Npoints_3                   =  3122
TFA_MeanMag_5               =  10.24577
TFA_RMS_5                   =   0.15642
Decorr_constant_term_6      =     10.0894399398392
Decorr_constant_term_err_6  =      0.0000325849746
LCColumn_1_coeff_1_6        =      0.0092745178509
LCColumn_1_coeff_err_1_6    =      0.0000059117875
LCColumn_1_coeff_2_6        =      0.0002510444516
LCColumn_1_coeff_err_2_6    =      0.0000001956124
Decorr_chi2_6               =    945.72347
Mean_Mag_7                  =  10.24429
RMS_7                       =   0.02623
Expected_RMS_7              =   0.00101
Npoints_7                   =  3122
TFA_SR_MeanMag_9            =  10.24745
TFA_SR_RMS_9                =   0.15944
Decorr_constant_term_11     =     10.0830881231895
Decorr_constant_term_err_11 =      0.0000325849746
LCColumn_1_coeff_1_11       =      0.0097704933097
LCColumn_1_coeff_err_1_11   =      0.0000059117875
LCColumn_1_coeff_2_11       =      0.0002562034043
LCColumn_1_coeff_err_2_11   =      0.0000001956124
Decorr_chi2_11              =      5.15430
Mean_Mag_12                 =  10.24732
RMS_12                      =   0.00188
Expected_RMS_12             =   0.00101
Npoints_12                  =  3122

EOF

$VARTOOLS -l EXAMPLES/lc_list_tfa_sr_decorr -oneline -rms \
    -savelc \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1 \
    -TFA EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa 25.0 xycol 2 3 1 0 0 \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1 \
    -TFA_SR EXAMPLES/trendlist_tfa EXAMPLES/dates_tfa \
        decorr 0 1 1 2 \
        25.0 xycol 2 3 1 \
        1 EXAMPLES/OUTDIR1 1 EXAMPLES/OUTDIR1 \
        0 0.001 100 bin 100 \
    -o EXAMPLES/OUTDIR1 nameformat %s.test_tfa_sr_decorr \
    -decorr 1 1 1 0 1 1 2 0 \
    -rms -restorelc 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

# -wwz example 1
testnumber=$((testnumber+1))
echo "$testnumber. Testing -wwz example 1" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/8 -oneline \
    -wwz maxfreq 2.0 freqsamp 0.25 tau0 auto tau1 auto dtau 0.1 \
        outfulltransform EXAMPLES/OUTDIR1/ pm3d \
        outmaxtransform EXAMPLES/OUTDIR1
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/8
MaxWWZ_0            = 345.87167006071132
MaxWWZ_Freq_0       = 0.30645161290322581
MaxWWZ_TShift_0     = 53735.173920000001
MaxWWZ_Power_0      = 243.91899737448088
MaxWWZ_Amplitude_0  = 0.0019655476933700114
MaxWWZ_Neffective_0 = 1651.192187564548
MaxWWZ_AverageMag_0 = 10.611015587079519
Med_WWZ_0           = 135.53839042847693
Med_Freq_0          = 0.20967741935483872
Med_Power_0         = 116.72893440099938
Med_Amplitude_0     = 0.00096335163669205139
Med_Neffective_0    = 2188.0750923512305
Med_AverageMag_0    = 10.611486630808924

EOF

$VARTOOLS -i EXAMPLES/8 -oneline \
    -wwz maxfreq 2.0 freqsamp 0.25 tau0 auto tau1 auto dtau 0.1 \
        outfulltransform EXAMPLES/OUTDIR1/ pm3d \
        outmaxtransform EXAMPLES/OUTDIR1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout



# var/expr per-LC parameter tests

# Tier 1: -clip with expr sigclip
testnumber=$((testnumber+1))
echo "$testnumber. Testing -clip expr sigclip" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -clip expr '0.5' 1
EOF

cat > $goodout <<EOF
EXAMPLES/1  3121
EXAMPLES/2  3312
EXAMPLES/3  3417
EXAMPLES/4  3218
EXAMPLES/5  3903
EXAMPLES/6  3931
EXAMPLES/7  3626
EXAMPLES/8  3951
EXAMPLES/9  3954
EXAMPLES/10  3974
EOF

$VARTOOLS -l EXAMPLES/lc_list -clip expr '0.5' 1 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 1: -fluxtomag with expr
testnumber=$((testnumber+1))
echo "$testnumber. Testing -fluxtomag expr" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -fluxtomag expr '25.0' expr '0.0' -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2  22.48727   0.00393   0.00011  3313
EOF

$VARTOOLS -i EXAMPLES/2 -fluxtomag expr '25.0' expr '0.0' -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -magtoflux round-trip with -fluxtomag
testnumber=$((testnumber+1))
echo "$testnumber. Testing -magtoflux round-trip with -fluxtomag" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -fluxtomag 25 0 -magtoflux 25 -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2  10.11802   0.03663   0.00102  3313
EOF

$VARTOOLS -i EXAMPLES/2 -fluxtomag 25 0 -magtoflux 25 -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -magtoflux normalize
testnumber=$((testnumber+1))
echo "$testnumber. Testing -magtoflux normalize" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -magtoflux normalize -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2   0.99312   0.03340   0.00092  3313
EOF

$VARTOOLS -i EXAMPLES/2 -magtoflux normalize -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -magtoflux with expr
testnumber=$((testnumber+1))
echo "$testnumber. Testing -magtoflux expr" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -fluxtomag 25 0 -magtoflux expr '25.0' -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2  10.11802   0.03663   0.00102  3313
EOF

$VARTOOLS -i EXAMPLES/2 -fluxtomag 25 0 -magtoflux expr '25.0' -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 1: -medianfilter with expr
testnumber=$((testnumber+1))
echo "$testnumber. Testing -medianfilter expr" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -medianfilter expr '0.1' -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2   0.00015   0.00486   0.00102  3313
EOF

$VARTOOLS -i EXAMPLES/2 -medianfilter expr '0.1' -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 1: -Killharm with expr period
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Killharm fix with expr period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -Killharm fix 1 expr '1.234' 1 0 0
EOF

cat > $goodout <<EOF
Name                                 = EXAMPLES/2
Killharm_Mean_Mag_0                  =  10.12232
Killharm_Period_1_0                  =     1.23400000
Killharm_Per1_Fundamental_Sincoeff_0 =  -0.04494
Killharm_Per1_Fundamental_Coscoeff_0 =  -0.02218
Killharm_Per1_Harm_2_Sincoeff_0      =  -0.00043
Killharm_Per1_Harm_2_Coscoeff_0      =  -0.00009
Killharm_Per1_Amplitude_0            =   0.10024

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -Killharm fix 1 expr '1.234' 1 0 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2A: -phase with expr period
testnumber=$((testnumber+1))
echo "$testnumber. Testing -phase expr period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -LS 0.1 10.0 0.1 1 0 -phase expr '1.234' -stats t median
EOF

cat > $goodout <<EOF
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308 0.56012155591449675
EOF

$VARTOOLS -i EXAMPLES/2 -LS 0.1 10.0 0.1 1 0 -phase expr '1.234' -stats t median \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2A: -phase with var from LS
testnumber=$((testnumber+1))
echo "$testnumber. Testing -phase var LS_Period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -LS 0.1 10.0 0.1 1 0 -phase var LS_Period_1_0 -stats t median
EOF

cat > $goodout <<EOF
EXAMPLES/2     1.23440877 -4000.59209    0.99619   45.98308 0.55819222755547315
EOF

$VARTOOLS -i EXAMPLES/2 -LS 0.1 10.0 0.1 1 0 -phase var LS_Period_1_0 -stats t median \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2B: -Injectharm with expr period
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injectharm expr period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -Injectharm expr '1.234' 0 ampfix 0.01 phasefix 0.0 0 -rms
EOF

cat > $goodout <<EOF
Name                           = EXAMPLES/2
Injectharm_Period_0            =     1.23400000
Injectharm_Fundamental_Amp_0   =   0.01000
Injectharm_Fundamental_Phase_0 =   0.00000

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -Injectharm expr '1.234' 0 ampfix 0.01 phasefix 0.0 0 -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 1: -autocorrelation with expr step
testnumber=$((testnumber+1))
echo "$testnumber. Testing -autocorrelation expr step" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -autocorrelation 0.001 0.1 expr '0.001' EXAMPLES/OUTDIR1 -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2  10.11802   0.03663   0.00102  3313
EOF

$VARTOOLS -i EXAMPLES/2 -autocorrelation 0.001 0.1 expr '0.001' EXAMPLES/OUTDIR1 -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 1: -dftclean with expr nbeam
testnumber=$((testnumber+1))
echo "$testnumber. Testing -dftclean expr nbeam" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -dftclean expr '5'
EOF

cat > $goodout <<EOF
Name = EXAMPLES/2

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -dftclean expr '5' \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2C: -addnoise with expr parameters
testnumber=$((testnumber+1))
echo "$testnumber. Testing -addnoise expr parameters" > /dev/stderr

cat > $testc <<EOF
gawk '{print \$1, 0., 0.005}' EXAMPLES/1 | \
./vartools -i - -randseed 1 \
    -addnoise wavelet gamma expr '0.99' sig_red expr '0.005' sig_white expr '0.005'
EOF

cat > $goodout <<EOF
stdin
EOF

gawk '{print $1, 0., 0.005}' EXAMPLES/1 | \
$VARTOOLS -i - -randseed 1 \
    -addnoise wavelet gamma expr '0.99' sig_red expr '0.005' sig_white expr '0.005' \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2C: -binlc with expr nbins
testnumber=$((testnumber+1))
echo "$testnumber. Testing -binlc expr nbins" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -binlc average nbins expr '100' tcenter -rms
EOF

cat > $goodout <<EOF
EXAMPLES/2  10.12140   0.03592   0.00045    38
EOF

$VARTOOLS -i EXAMPLES/2 -binlc average nbins expr '100' tcenter -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Tier 2A: -Starspot with expr period
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Starspot expr period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/8 -oneline \
    -Starspot expr '1.234' 0.001 0.001 0.001 1.0 0.001 0.001 10.6 0 0 0 0 0 0 0 0 0 0
EOF

cat > $goodout <<EOF
Name                   = EXAMPLES/8
Starspot_Period_0      =     1.23400000
Starspot_a_0           =   0.00100
Starspot_b_0           =   0.00100
Starspot_alpha_0       =   0.00100
Starspot_inclination_0 =   1.00000
Starspot_chi_0         =   0.00100
Starspot_psi0_0        =   0.00100
Starspot_mconst_0      =  10.60000
Starspot_chi2perdof_0  = 113.13806

EOF

$VARTOOLS -i EXAMPLES/8 -oneline \
    -Starspot expr '1.234' 0.001 0.001 0.001 1.0 0.001 0.001 10.6 0 0 0 0 0 0 0 0 0 0 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -expr listvar: per-star variable from first observation
testnumber=$((testnumber+1))
echo "$testnumber. Testing -expr listvar" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -expr listvar 'first_mag=mag' -expr 'dmag=mag-first_mag' -stats dmag mean
EOF

cat > $goodout <<EOF
#Name STATS_dmag_MEAN_2
EXAMPLES/1 0.1624527226137083
EXAMPLES/2 -0.0065831270751576364
EXAMPLES/3 -0.0079565876499850079
EXAMPLES/4 0.0021855500464824326
EXAMPLES/5 -0.0011844734819363707
EXAMPLES/6 0.0012255097889659265
EXAMPLES/7 0.0014383121897405874
EXAMPLES/8 0.0055278140005051851
EXAMPLES/9 -0.00130031360647431
EXAMPLES/10 0.004256706089582449
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -expr listvar 'first_mag=mag' -expr 'dmag=mag-first_mag' -stats dmag mean \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -expr const: constant variable available across all LCs
testnumber=$((testnumber+1))
echo "$testnumber. Testing -expr const" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
    -expr const 'offset=25.0' -expr 'newmag=mag+offset' -rms
EOF

cat > $goodout <<EOF
#Name Mean_Mag_2 RMS_2 Expected_RMS_2 Npoints_2
EXAMPLES/1  10.24745   0.15944   0.00101  3122
EXAMPLES/2  10.11802   0.03663   0.00102  3313
EXAMPLES/3  10.16674   0.00490   0.00104  3417
EXAMPLES/4  10.35142   0.00209   0.00114  3227
EXAMPLES/5  10.43962   0.00288   0.00114  3903
EXAMPLES/6  10.52762   0.00209   0.00121  3933
EXAMPLES/7  10.56966   0.00349   0.00116  3626
EXAMPLES/8  10.61152   0.00225   0.00125  3957
EXAMPLES/9  10.73139   0.00187   0.00133  3954
EXAMPLES/10  10.87781   0.00236   0.00143  3974
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
    -expr const 'offset=25.0' -expr 'newmag=mag+offset' -rms \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Aggregate vector functions: mean, stddev, median, mean(expr)
testnumber=$((testnumber+1))
echo "$testnumber. Testing aggregate vector functions" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -header \
  -expr listvar 'avg=mean(mag)' -expr listvar 'sd=stddev(mag)' \
  -expr listvar 'med=median(mag)' -expr listvar 'meansq=mean(mag*mag)' \
  -expr 'ca=avg' -expr 'cs=sd' -expr 'cm=med' -expr 'cmsq=meansq' \
  -stats ca,cs,cm,cmsq mean
EOF

cat > $goodout <<EOF
#Name STATS_ca_MEAN_8 STATS_cs_MEAN_8 STATS_cm_MEAN_8 STATS_cmsq_MEAN_8
EXAMPLES/1 10.247452722613708 0.15946976931434603 10.18585 105.03570976391414
EXAMPLES/2 10.118016872924841 0.036640196913116763 10.1099 102.37560753959855
EXAMPLES/3 10.166743412350014 0.0048962905656505422 10.16667 103.36269557920772
EXAMPLES/4 10.351415550046482 0.002091571052204289 10.351430000000001 107.15180826305794
EXAMPLES/5 10.439615526518065 0.0028808502349334541 10.43952 108.9855806386887
EXAMPLES/6 10.527615509788966 0.002089873680324577 10.527469999999999 110.83069268841068
EXAMPLES/7 10.569658312189741 0.0034880950030798533 10.569419999999999 111.717688999893
EXAMPLES/8 10.611517814000507 0.0022502571019889697 10.611560000000003 112.6043153792274
EXAMPLES/9 10.731389686393525 0.0018673694762206079 10.731199999999999 115.16272808742018
EXAMPLES/10 10.877806706089583 0.0023627959129451301 10.877734999999999 118.32668431644719
EOF

$VARTOOLS -l EXAMPLES/lc_list -header \
  -expr listvar 'avg=mean(mag)' -expr listvar 'sd=stddev(mag)' \
  -expr listvar 'med=median(mag)' -expr listvar 'meansq=mean(mag*mag)' \
  -expr 'ca=avg' -expr 'cs=sd' -expr 'cm=med' -expr 'cmsq=meansq' \
  -stats ca,cs,cm,cmsq mean \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -startcommandnumber: shifts output column suffixes by N
testnumber=$((testnumber+1))
echo "$testnumber. Testing -startcommandnumber shifts suffixes" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -rms -oneline -startcommandnumber 7
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/2
Mean_Mag_7     =  10.11802
RMS_7          =   0.03663
Expected_RMS_7 =   0.00102
Npoints_7      =  3313

EOF

$VARTOOLS -i EXAMPLES/2 -rms -oneline -startcommandnumber 7 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -startcommandnumber: does not override an explicit -columnsuffix
testnumber=$((testnumber+1))
echo "$testnumber. Testing -startcommandnumber respects -columnsuffix" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -columnsuffix tag -rms -oneline -startcommandnumber 7
EOF

cat > $goodout <<EOF
Name             = EXAMPLES/2
Mean_Mag_tag     =  10.11802
RMS_tag          =   0.03663
Expected_RMS_tag =   0.00102
Npoints_tag      =  3313

EOF

$VARTOOLS -i EXAMPLES/2 -columnsuffix tag -rms -oneline -startcommandnumber 7 \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -printallscalars: emits VARTOOLS_SCALAR: lines for user-defined scalars
testnumber=$((testnumber+1))
echo "$testnumber. Testing -printallscalars emits scalar variables" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -expr scalar 'myvar=42.5' -rms -oneline -printallscalars
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/2
Mean_Mag_1     =  10.11802
RMS_1          =   0.03663
Expected_RMS_1 =   0.00102
Npoints_1      =  3313
VARTOOLS_SCALAR:myvar = 42.5

EOF

$VARTOOLS -i EXAMPLES/2 -expr scalar 'myvar=42.5' -rms -oneline -printallscalars \
> $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -printallscalars: emits a per-LC listvar with the correct value for each LC.
# Compare rounded to 10 significant figures to avoid last-ULP flakiness.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -printallscalars per-LC listvar values" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list -expr listvar 'lvar=mean(mag)' \
  -rms -oneline -printallscalars
EOF

# Extract only the VARTOOLS_SCALAR: lvar values and round to 10 sig figs.
$VARTOOLS -l EXAMPLES/lc_list -expr listvar 'lvar=mean(mag)' \
  -rms -oneline -printallscalars \
| gawk '/^VARTOOLS_SCALAR:lvar/ { printf "%.10g\n", $3 }' > $testout

lastcode=$?

cat > $goodout <<EOF
10.24745272
10.11801687
10.16674341
10.35141555
10.43961553
10.52761551
10.56965831
10.61151781
10.73138969
10.87780671
EOF

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -printallscalars: error when used without -oneline
testnumber=$((testnumber+1))
echo "$testnumber. Testing -printallscalars errors without -oneline" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -rms -printallscalars
EOF

$VARTOOLS -i EXAMPLES/2 -rms -printallscalars > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -printallscalars without -oneline to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "requires -oneline" $testout ; then
    cat > /dev/stderr <<EOF
-printallscalars without -oneline did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -percentileratios defaults
testnumber=$((testnumber+1))
echo "$testnumber. Testing -percentileratios defaults" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -percentileratios
EOF

cat > $goodout <<EOF
Name                                     = EXAMPLES/2
PERCENTILERATIOS_amp_PCT5.00_PCT95.00_0  = 0.099200000000001509
PERCENTILERATIOS_asym_PCT5.00_PCT95.00_0 = 1.6174142480211142
PERCENTILERATIOS_amp_PCT1.00_PCT99.00_0  = 0.10357600000000033
PERCENTILERATIOS_asym_PCT1.00_PCT99.00_0 = 1.6031959563790361
PERCENTILERATIOS_medmeddev_over_stddev_0 = 0.90883791042289785

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -percentileratios > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -percentileratios percentilepairs with floats and auto-swap of p > q
testnumber=$((testnumber+1))
echo "$testnumber. Testing -percentileratios percentilepairs (floats + auto-swap)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -percentileratios percentilepairs 10:90,20:80,2.5:97.5,95:5
EOF

cat > $goodout <<EOF
Name                                      = EXAMPLES/2
PERCENTILERATIOS_amp_PCT10.00_PCT90.00_0  = 0.095580015092060933
PERCENTILERATIOS_asym_PCT10.00_PCT90.00_0 = 1.6417903599226138
PERCENTILERATIOS_amp_PCT20.00_PCT80.00_0  = 0.082460015092062022
PERCENTILERATIOS_asym_PCT20.00_PCT80.00_0 = 1.637875088966307
PERCENTILERATIOS_amp_PCT2.50_PCT97.50_0   = 0.10139999999999993
PERCENTILERATIOS_asym_PCT2.50_PCT97.50_0  = 1.606683804627252
PERCENTILERATIOS_amp_PCT5.00_PCT95.00_0   = 0.099200000000001509
PERCENTILERATIOS_asym_PCT5.00_PCT95.00_0  = 1.6174142480211142
PERCENTILERATIOS_medmeddev_over_stddev_0  = 0.90883791042289785

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -percentileratios percentilepairs 10:90,20:80,2.5:97.5,95:5 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -percentileratios percentilepairs duplicate-after-swap rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -percentileratios percentilepairs duplicate rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -percentileratios percentilepairs 5:95,95:5
EOF

$VARTOOLS -i EXAMPLES/2 -percentileratios percentilepairs 5:95,95:5 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -percentileratios duplicate-pair invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "duplicate percentile pair" $testout ; then
    cat > /dev/stderr <<EOF
-percentileratios duplicate-pair invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -percentileratios maskpoints
testnumber=$((testnumber+1))
echo "$testnumber. Testing -percentileratios maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -percentileratios maskpoints mask
EOF

cat > $goodout <<EOF
Name                                     = EXAMPLES/2
PERCENTILERATIOS_amp_PCT5.00_PCT95.00_1  = 0.098599999999999355
PERCENTILERATIOS_asym_PCT5.00_PCT95.00_1 = 2.0621118012422577
PERCENTILERATIOS_amp_PCT1.00_PCT99.00_1  = 0.10313402307337327
PERCENTILERATIOS_asym_PCT1.00_PCT99.00_1 = 1.9951197643566312
PERCENTILERATIOS_medmeddev_over_stddev_1 = 0.80368214904111612

EOF

$VARTOOLS -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -percentileratios maskpoints mask > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -beyondNsigma defaults
testnumber=$((testnumber+1))
echo "$testnumber. Testing -beyondNsigma defaults" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -beyondNsigma
EOF

cat > $goodout <<EOF
Name                            = EXAMPLES/2
BEYONDNSIGMA_frac_above_N1.00_0 = 0.31150015092061578
BEYONDNSIGMA_frac_below_N1.00_0 = 0.08421370359191066
BEYONDNSIGMA_frac_above_N3.00_0 = 0
BEYONDNSIGMA_frac_below_N3.00_0 = 0
BEYONDNSIGMA_frac_above_N5.00_0 = 0
BEYONDNSIGMA_frac_below_N5.00_0 = 0

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -beyondNsigma > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -beyondNsigma Nvalues + useMAD
testnumber=$((testnumber+1))
echo "$testnumber. Testing -beyondNsigma Nvalues + useMAD" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -beyondNsigma Nvalues 0.5,1.0,1.5 useMAD
EOF

cat > $goodout <<EOF
Name                            = EXAMPLES/2
BEYONDNSIGMA_frac_above_N0.50_0 = 0.3932991246604286
BEYONDNSIGMA_frac_below_N0.50_0 = 0.29670993057651673
BEYONDNSIGMA_frac_above_N1.00_0 = 0.22155146392997283
BEYONDNSIGMA_frac_below_N1.00_0 = 0
BEYONDNSIGMA_frac_above_N1.50_0 = 0
BEYONDNSIGMA_frac_below_N1.50_0 = 0

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -beyondNsigma Nvalues 0.5,1.0,1.5 useMAD > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -beyondNsigma N <= 0 rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -beyondNsigma N<=0 rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -beyondNsigma Nvalues -1,2
EOF

$VARTOOLS -i EXAMPLES/2 -beyondNsigma Nvalues -1,2 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -beyondNsigma N<=0 invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "must be > 0" $testout ; then
    cat > /dev/stderr <<EOF
-beyondNsigma N<=0 invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -beyondNsigma duplicate N rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -beyondNsigma duplicate-N rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -beyondNsigma Nvalues 1,2,1
EOF

$VARTOOLS -i EXAMPLES/2 -beyondNsigma Nvalues 1,2,1 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -beyondNsigma duplicate-N invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "duplicate N value" $testout ; then
    cat > /dev/stderr <<EOF
-beyondNsigma duplicate-N invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -beyondNsigma maskpoints
testnumber=$((testnumber+1))
echo "$testnumber. Testing -beyondNsigma maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -beyondNsigma maskpoints mask
EOF

cat > $goodout <<EOF
Name                            = EXAMPLES/2
BEYONDNSIGMA_frac_above_N1.00_1 = 0.307798800184587
BEYONDNSIGMA_frac_below_N1.00_1 = 0.00092293493308721734
BEYONDNSIGMA_frac_above_N3.00_1 = 0
BEYONDNSIGMA_frac_below_N3.00_1 = 0
BEYONDNSIGMA_frac_above_N5.00_1 = 0
BEYONDNSIGMA_frac_below_N5.00_1 = 0

EOF

$VARTOOLS -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -beyondNsigma maskpoints mask > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -slopestats defaults
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats defaults" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -slopestats
EOF

cat > $goodout <<EOF
Name                          = EXAMPLES/2
SLOPESTATS_median_abs_dmdt_0  = 1.2121212115632392
SLOPESTATS_max_abs_dmdt_0     = 15.000000037872484
SLOPESTATS_mad_dmdt_0         = 1.7975757567482837
SLOPESTATS_frac_above_T3.00_0 = 0.008152173913043478
SLOPESTATS_frac_below_T3.00_0 = 0.008152173913043478

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -slopestats > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -slopestats bintime + threshold + maxgap + useMAD
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats bintime+threshold+maxgap+useMAD" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -slopestats bintime 10,30 threshold 1,2,3 maxgap 0.5 useMAD
EOF

cat > $goodout <<EOF
Name                                  = EXAMPLES/2
SLOPESTATS_median_abs_dmdt_BT10.00_0  = 0.18395683317911915
SLOPESTATS_max_abs_dmdt_BT10.00_0     = 1.8870292863939131
SLOPESTATS_mad_dmdt_BT10.00_0         = 0.27324690870655383
SLOPESTATS_frac_above_T1.00_BT10.00_0 = 0.14373088685015289
SLOPESTATS_frac_below_T1.00_BT10.00_0 = 0.14525993883792049
SLOPESTATS_frac_above_T2.00_BT10.00_0 = 0.021406727828746176
SLOPESTATS_frac_below_T2.00_BT10.00_0 = 0.021406727828746176
SLOPESTATS_frac_above_T3.00_BT10.00_0 = 0.0076452599388379203
SLOPESTATS_frac_below_T3.00_BT10.00_0 = 0.0045871559633027525
SLOPESTATS_median_abs_dmdt_BT30.00_0  = 0.16369175165924241
SLOPESTATS_max_abs_dmdt_BT30.00_0     = 0.95214562176006601
SLOPESTATS_mad_dmdt_BT30.00_0         = 0.25335418510495206
SLOPESTATS_frac_above_T1.00_BT30.00_0 = 0.082304526748971193
SLOPESTATS_frac_below_T1.00_BT30.00_0 = 0.094650205761316872
SLOPESTATS_frac_above_T2.00_BT30.00_0 = 0.00411522633744856
SLOPESTATS_frac_below_T2.00_BT30.00_0 = 0
SLOPESTATS_frac_above_T3.00_BT30.00_0 = 0.00411522633744856
SLOPESTATS_frac_below_T3.00_BT30.00_0 = 0

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -slopestats bintime 10,30 threshold 1,2,3 maxgap 0.5 useMAD > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -slopestats binshift (multiplicative half-bin shift)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats binshift" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -slopestats bintime 10 binshift 0.5 threshold 3
EOF

cat > $goodout <<EOF
Name                                  = EXAMPLES/2
SLOPESTATS_median_abs_dmdt_BT10.00_0  = 0.17934994034448781
SLOPESTATS_max_abs_dmdt_BT10.00_0     = 1.5830546260755221
SLOPESTATS_mad_dmdt_BT10.00_0         = 0.26197217352624952
SLOPESTATS_frac_above_T3.00_BT10.00_0 = 0.0043988269794721412
SLOPESTATS_frac_below_T3.00_BT10.00_0 = 0.0058651026392961877

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -slopestats bintime 10 binshift 0.5 threshold 3 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -slopestats maskpoints
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -slopestats maskpoints mask
EOF

cat > $goodout <<EOF
Name                          = EXAMPLES/2
SLOPESTATS_median_abs_dmdt_1  = 1.2390955386939013
SLOPESTATS_max_abs_dmdt_1     = 12.65306107442264
SLOPESTATS_mad_dmdt_1         = 1.8229270293118238
SLOPESTATS_frac_above_T3.00_1 = 0.008771929824561403
SLOPESTATS_frac_below_T3.00_1 = 0.0083102493074792248

EOF

$VARTOOLS -i EXAMPLES/2 -expr 'mask=(t<53740)' -oneline -slopestats maskpoints mask > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -slopestats bintime <= 0 rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats bintime<=0 rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -slopestats bintime -1,5
EOF

$VARTOOLS -i EXAMPLES/2 -slopestats bintime -1,5 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -slopestats bintime<=0 invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "must be > 0" $testout ; then
    cat > /dev/stderr <<EOF
-slopestats bintime<=0 invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -slopestats duplicate bintime rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats duplicate-bintime rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -slopestats bintime 5,10,5
EOF

$VARTOOLS -i EXAMPLES/2 -slopestats bintime 5,10,5 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -slopestats duplicate-bintime invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "duplicate bintime value" $testout ; then
    cat > /dev/stderr <<EOF
-slopestats duplicate-bintime invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -slopestats binshift without bintime rejected at parse time
testnumber=$((testnumber+1))
echo "$testnumber. Testing -slopestats binshift-without-bintime rejection" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -slopestats binshift 0.5
EOF

$VARTOOLS -i EXAMPLES/2 -slopestats binshift 0.5 > $testout 2>&1
lastcode=$?

if (( $lastcode == 0 )) ; then
    echo "Expected -slopestats binshift-without-bintime invocation to fail, but it succeeded." > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi

if ! grep -q "binshift requires bintime" $testout ; then
    cat > /dev/stderr <<EOF
-slopestats binshift-without-bintime invocation did not emit the expected error message.
Actual output:
--------------
EOF
    cat $testout > /dev/stderr
    rm -f $testc $testout $goodout
    exit 1
fi


# -CodyM defaults (single-stage)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyM defaults (single-stage)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyM trendwindow 10
EOF

cat > $goodout <<EOF
Name            = EXAMPLES/2
CODYM_M_0       = 0.34038915044589391
CODYM_d10_0     = 0.0040003534728282799
CODYM_dmed_0    = -0.0083847425301915024
CODYM_sigma_d_0 = 0.036385108005927584
CODYM_Npoints_0 = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyM trendwindow 10 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyM two-stage (outlierwindow + sigclip 3)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyM two-stage (outlierwindow + sigclip 3)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyM trendwindow 10 outlierwindow 0.1 sigclip 3
EOF

cat > $goodout <<EOF
Name            = EXAMPLES/2
CODYM_M_0       = 0.34169463392785115
CODYM_d10_0     = 0.0040036509000816491
CODYM_dmed_0    = -0.0084421319796881278
CODYM_sigma_d_0 = 0.036423700122834544
CODYM_Npoints_0 = 3289

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyM trendwindow 10 outlierwindow 0.1 sigclip 3 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyM sigclip 0 (rejection disabled)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyM sigclip 0 (rejection disabled)" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyM trendwindow 10 sigclip 0
EOF

cat > $goodout <<EOF
Name            = EXAMPLES/2
CODYM_M_0       = 0.34038915044589391
CODYM_d10_0     = 0.0040003534728282799
CODYM_dmed_0    = -0.0083847425301915024
CODYM_sigma_d_0 = 0.036385108005927584
CODYM_Npoints_0 = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyM trendwindow 10 sigclip 0 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyM expr-sourced trendwindow / sigclip
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyM expr-sourced parameters" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyM trendwindow expr "5.0" sigclip expr "5.0"
EOF

cat > $goodout <<EOF
Name            = EXAMPLES/2
CODYM_M_0       = 0.37083243160663965
CODYM_d10_0     = 0.0066867655765035826
CODYM_dmed_0    = -0.0062409714889124501
CODYM_sigma_d_0 = 0.034861398204591568
CODYM_Npoints_0 = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyM trendwindow expr "5.0" sigclip expr "5.0" > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyQ fix period
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyQ fix period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyQ fix 1.234 trendwindow 10
EOF

cat > $goodout <<EOF
Name              = EXAMPLES/2
CODYQ_Q_0         = 0.021476790867738699
CODYQ_Period_0    = 1.234
CODYQ_RMS_raw_0   = 0.036385108005927584
CODYQ_RMS_resid_0 = 0.0054261505762668374
CODYQ_Sigma_0     = 0.0010162080994057857
CODYQ_Npoints_0   = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyQ fix 1.234 trendwindow 10 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyQ aov-sourced period (exercises the period-backref dispatch)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyQ aov-sourced period" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -aov 0.5 4.0 0.1 5 1 0 -CodyQ aov trendwindow 10
EOF

cat > $goodout <<EOF
Name               = EXAMPLES/2
Period_1_0         =     1.23371348
AOV_1_0            = 8257.95780
AOV_SNR_1_0        = 164.58451
AOV_NEG_LN_FAP_1_0 = 4799.57972
CODYQ_Q_1          = 0.021973712793508824
CODYQ_Period_1     = 1.2337134841704938
CODYQ_RMS_raw_1    = 0.036385108005927584
CODYQ_RMS_resid_1  = 0.0054863886090008732
CODYQ_Sigma_1      = 0.0010162080994057857
CODYQ_Npoints_1    = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -aov 0.5 4.0 0.1 5 1 0 -CodyQ aov trendwindow 10 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyQ phasesmooth (non-default 0.5)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyQ phasesmooth 0.5" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyQ fix 1.234 trendwindow 10 phasesmooth 0.5
EOF

cat > $goodout <<EOF
Name              = EXAMPLES/2
CODYQ_Q_0         = 0.11757116907895332
CODYQ_Period_0    = 1.234
CODYQ_RMS_raw_0   = 0.036385108005927584
CODYQ_RMS_resid_0 = 0.01251243080372607
CODYQ_Sigma_0     = 0.0010162080994057857
CODYQ_Npoints_0   = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyQ fix 1.234 trendwindow 10 phasesmooth 0.5 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -CodyQ expr-sourced period / trendwindow / phasesmooth
testnumber=$((testnumber+1))
echo "$testnumber. Testing -CodyQ expr-sourced parameters" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -CodyQ expr "1.234" trendwindow expr "5.0" phasesmooth expr "0.25"
EOF

cat > $goodout <<EOF
Name              = EXAMPLES/2
CODYQ_Q_0         = 0.073194472640070604
CODYQ_Period_0    = 1.234
CODYQ_RMS_raw_0   = 0.034861398204591568
CODYQ_RMS_resid_0 = 0.0094821719887684536
CODYQ_Sigma_0     = 0.0010162080994057857
CODYQ_Npoints_0   = 3313

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -CodyQ expr "1.234" trendwindow expr "5.0" phasesmooth expr "0.25" > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -structurefunction default squared + fitDRW
testnumber=$((testnumber+1))
echo "$testnumber. Testing -structurefunction squared + fitDRW" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -structurefunction bins log 20 fitDRW
EOF

cat > $goodout <<EOF
Name                          = EXAMPLES/2
STRUCTUREFUNCTION_SIGMA_0     = 0.036289290761141714
STRUCTUREFUNCTION_TAU_0       = 1.6593021004619268
STRUCTUREFUNCTION_CHI2_0      = 6306.1228817830288
STRUCTUREFUNCTION_DOF_0       = 18
STRUCTUREFUNCTION_CONVERGED_0 = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -structurefunction bins log 20 fitDRW > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -structurefunction estimator mad + fitDRW
testnumber=$((testnumber+1))
echo "$testnumber. Testing -structurefunction mad + fitDRW" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -structurefunction bins log 20 estimator mad fitDRW
EOF

cat > $goodout <<EOF
Name                          = EXAMPLES/2
STRUCTUREFUNCTION_SIGMA_0     = 0.037832216909965015
STRUCTUREFUNCTION_TAU_0       = 4.4931607195581433
STRUCTUREFUNCTION_CHI2_0      = 9250.2078644940284
STRUCTUREFUNCTION_DOF_0       = 18
STRUCTUREFUNCTION_CONVERGED_0 = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -structurefunction bins log 20 estimator mad fitDRW > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -structurefunction reportsfvalsintable, log binning
testnumber=$((testnumber+1))
echo "$testnumber. Testing -structurefunction reportsfvalsintable log binning" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -structurefunction bins log 20 reportsfvalsintable 0.1,1,10
EOF

cat > $goodout <<EOF
Name                           = EXAMPLES/2
STRUCTUREFUNCTION_DT_0_0       = 0.091613538155797869
STRUCTUREFUNCTION_SF_0_0       = 0.015778077239596733
STRUCTUREFUNCTION_SIGMA_SF_0_0 = 0.00027416304421348168
STRUCTUREFUNCTION_NPAIRS_0_0   = 66716
STRUCTUREFUNCTION_DT_1_0       = 0.84355225856387461
STRUCTUREFUNCTION_SF_1_0       = 0.047899353327422942
STRUCTUREFUNCTION_SIGMA_SF_1_0 = 0.00083230879939836567
STRUCTUREFUNCTION_NPAIRS_1_0   = 305964
STRUCTUREFUNCTION_DT_2_0       = 7.7671971550547694
STRUCTUREFUNCTION_SF_2_0       = 0.052837654135951463
STRUCTUREFUNCTION_SIGMA_SF_2_0 = 0.0009181177076923576
STRUCTUREFUNCTION_NPAIRS_2_0   = 1243684

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -structurefunction bins log 20 reportsfvalsintable 0.1,1,10 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -structurefunction linear bins + explicit lagrange + reportsfvalsintable
testnumber=$((testnumber+1))
echo "$testnumber. Testing -structurefunction linear binning + lagrange" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -structurefunction bins linear 15 lagrange 0.05 20 reportsfvalsintable 0.1,1,10
EOF

cat > $goodout <<EOF
Name                           = EXAMPLES/2
STRUCTUREFUNCTION_DT_0_0       = 0.71499999999999997
STRUCTUREFUNCTION_SF_0_0       = 0.038561010626104786
STRUCTUREFUNCTION_SIGMA_SF_0_0 = 0.00067004387801257274
STRUCTUREFUNCTION_NPAIRS_0_0   = 601719
STRUCTUREFUNCTION_DT_1_0       = 0.71499999999999997
STRUCTUREFUNCTION_SF_1_0       = 0.038561010626104786
STRUCTUREFUNCTION_SIGMA_SF_1_0 = 0.00067004387801257274
STRUCTUREFUNCTION_NPAIRS_1_0   = 601719
STRUCTUREFUNCTION_DT_2_0       = 10.024999999999999
STRUCTUREFUNCTION_SF_2_0       = 0.02448494063825175
STRUCTUREFUNCTION_SIGMA_SF_2_0 = 0.00042545525420061014
STRUCTUREFUNCTION_NPAIRS_2_0   = 251080

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -structurefunction bins linear 15 lagrange 0.05 20 reportsfvalsintable 0.1,1,10 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -structurefunction edges binning + reportsfvalsintable
testnumber=$((testnumber+1))
echo "$testnumber. Testing -structurefunction edges binning + reportsfvalsintable" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -structurefunction bins edges 0.01,0.1,1,10 reportsfvalsintable 0.05,5
EOF

cat > $goodout <<EOF
Name                           = EXAMPLES/2
STRUCTUREFUNCTION_DT_0_0       = 0.055
STRUCTUREFUNCTION_SF_0_0       = 0.0096206851358344031
STRUCTUREFUNCTION_SIGMA_SF_0_0 = 0.0001671709603271766
STRUCTUREFUNCTION_NPAIRS_0_0   = 152719
STRUCTUREFUNCTION_DT_1_0       = 5.5
STRUCTUREFUNCTION_SF_1_0       = 0.053909790117470532
STRUCTUREFUNCTION_SIGMA_SF_1_0 = 0.00093674735819035393
STRUCTUREFUNCTION_NPAIRS_1_0   = 2608466

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -structurefunction bins edges 0.01,0.1,1,10 reportsfvalsintable 0.05,5 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit default (mean fit)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit default" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.03258302975514598
DRWFIT_TAU_0        = 0.73943151146814923
DRWFIT_MU_0         = 10.121998573339877
DRWFIT_LNL_0        = 15193.055294575444
DRWFIT_DLNL_NOISE_0 = 2826062.4530606419
DRWFIT_DLNL_INF_0   = 2788614.1076523019
DRWFIT_CONVERGED_0  = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit mean fix
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit mean fix" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit mean fix 10.12
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.032414190615549295
DRWFIT_TAU_0        = 0.73228894025417113
DRWFIT_MU_0         = 10.119999999999999
DRWFIT_LNL_0        = 15193.018493301399
DRWFIT_DLNL_NOISE_0 = 2826062.4162593675
DRWFIT_DLNL_INF_0   = 2788963.2565213577
DRWFIT_CONVERGED_0  = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit mean fix 10.12 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit mean subtract
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit mean subtract" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit mean subtract
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.033936538303611118
DRWFIT_TAU_0        = 0.79964531959857765
DRWFIT_MU_0         = -nan
DRWFIT_LNL_0        = 15192.274293364961
DRWFIT_DLNL_NOISE_0 = 2826061.6720594247
DRWFIT_DLNL_INF_0   = 2785766.9008519035
DRWFIT_CONVERGED_0  = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit mean subtract > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit save aux file
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit save" > /dev/stderr

drwsavedir=$(mktemp -d /tmp/vartools_unittest_drw.XXXXXX)

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit save $drwsavedir
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.03258302975514598
DRWFIT_TAU_0        = 0.73943151146814923
DRWFIT_MU_0         = 10.121998573339877
DRWFIT_LNL_0        = 15193.055294575444
DRWFIT_DLNL_NOISE_0 = 2826062.4530606419
DRWFIT_DLNL_INF_0   = 2788614.1076523019
DRWFIT_CONVERGED_0  = 1

aux_nlines = 3314
# t x sig_meas x_hat_fwd Omega_fwd chi_fwd x_smoothed Omega_smoothed
53725.173920000001 10.124599999999999 0.0011999999999999999 10.121998573339877 0.0010616538280247283 0.079785833858979222 10.124375071672379 1.2398035508810874e-06
EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit save $drwsavedir > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    rm -rf $drwsavedir
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

echo "aux_nlines = $(wc -l < $drwsavedir/2.drwfit)" >> $testout
head -2 $drwsavedir/2.drwfit >> $testout
rm -rf $drwsavedir

CompareOutput $testnumber $testc $testout $goodout


# -drwfit correctlc smoothed -> chi2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit correctlc smoothed" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit correctlc smoothed -chi2
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.03258302975514598
DRWFIT_TAU_0        = 0.73943151146814923
DRWFIT_MU_0         = 10.121998573339877
DRWFIT_LNL_0        = 15193.055294575444
DRWFIT_DLNL_NOISE_0 = 2826062.4530606419
DRWFIT_DLNL_INF_0   = 2788614.1076523019
DRWFIT_CONVERGED_0  = 1
Chi2_1              =      0.46196
Weighted_Mean_Mag_1 =   0.00000

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit correctlc smoothed -chi2 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit correctlc forecast -> chi2
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit correctlc forecast" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit correctlc forecast -chi2
EOF

cat > $goodout <<EOF
Name                = EXAMPLES/2
DRWFIT_SIGMA_0      = 0.03258302975514598
DRWFIT_TAU_0        = 0.73943151146814923
DRWFIT_MU_0         = 10.121998573339877
DRWFIT_LNL_0        = 15193.055294575444
DRWFIT_DLNL_NOISE_0 = 2826062.4530606419
DRWFIT_DLNL_INF_0   = 2788614.1076523019
DRWFIT_CONVERGED_0  = 1
Chi2_1              =     22.22477
Weighted_Mean_Mag_1 =  -0.00006

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit correctlc forecast -chi2 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -drwfit modelvar smoothed -> stats
testnumber=$((testnumber+1))
echo "$testnumber. Testing -drwfit modelvar smoothed" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -drwfit modelvar smoothed drwmod -stats drwmod mean,stddev
EOF

cat > $goodout <<EOF
Name                  = EXAMPLES/2
DRWFIT_SIGMA_0        = 0.03258302975514598
DRWFIT_TAU_0          = 0.73943151146814923
DRWFIT_MU_0           = 10.121998573339877
DRWFIT_LNL_0          = 15193.055294575444
DRWFIT_DLNL_NOISE_0   = 2826062.4530606419
DRWFIT_DLNL_INF_0     = 2788614.1076523019
DRWFIT_CONVERGED_0    = 1
STATS_drwmod_MEAN_1   = 10.118017391296904
STATS_drwmod_STDDEV_1 = 0.036618287232904424

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -drwfit modelvar smoothed drwmod -stats drwmod mean,stddev > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength default (k=3)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength default" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -runlength
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_0    = 323
RUNLENGTH_ABOVE_NRUNS_0     = 27
RUNLENGTH_ABOVE_MEANLEN_0   = 61.222222222222221
RUNLENGTH_BELOW_MAXLEN_0    = 311
RUNLENGTH_BELOW_NRUNS_0     = 23
RUNLENGTH_BELOW_MEANLEN_0   = 71.956521739130437
RUNLENGTH_OUTHIGH_MAXLEN_0  = 0
RUNLENGTH_OUTHIGH_NRUNS_0   = 0
RUNLENGTH_OUTHIGH_MEANLEN_0 = -nan
RUNLENGTH_OUTLOW_MAXLEN_0   = 0
RUNLENGTH_OUTLOW_NRUNS_0    = 0
RUNLENGTH_OUTLOW_MEANLEN_0  = -nan
RUNLENGTH_MEDIAN_0          = 10.1099
RUNLENGTH_MAD_0             = 0.04938390000000082
RUNLENGTH_K_0               = 3

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -runlength > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength k 1.0 (tighter band: OUTHIGH runs appear, OUTLOW still empty)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength k 1.0" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -runlength k 1.0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_0    = 323
RUNLENGTH_ABOVE_NRUNS_0     = 27
RUNLENGTH_ABOVE_MEANLEN_0   = 61.222222222222221
RUNLENGTH_BELOW_MAXLEN_0    = 311
RUNLENGTH_BELOW_NRUNS_0     = 23
RUNLENGTH_BELOW_MEANLEN_0   = 71.956521739130437
RUNLENGTH_OUTHIGH_MAXLEN_0  = 110
RUNLENGTH_OUTHIGH_NRUNS_0   = 44
RUNLENGTH_OUTHIGH_MEANLEN_0 = 16.681818181818183
RUNLENGTH_OUTLOW_MAXLEN_0   = 0
RUNLENGTH_OUTLOW_NRUNS_0    = 0
RUNLENGTH_OUTLOW_MEANLEN_0  = -nan
RUNLENGTH_MEDIAN_0          = 10.1099
RUNLENGTH_MAD_0             = 0.04938390000000082
RUNLENGTH_K_0               = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -runlength k 1.0 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength k 0.5 (both OUTHIGH and OUTLOW runs present)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength k 0.5" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -runlength k 0.5
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_0    = 323
RUNLENGTH_ABOVE_NRUNS_0     = 27
RUNLENGTH_ABOVE_MEANLEN_0   = 61.222222222222221
RUNLENGTH_BELOW_MAXLEN_0    = 311
RUNLENGTH_BELOW_NRUNS_0     = 23
RUNLENGTH_BELOW_MEANLEN_0   = 71.956521739130437
RUNLENGTH_OUTHIGH_MAXLEN_0  = 182
RUNLENGTH_OUTHIGH_NRUNS_0   = 24
RUNLENGTH_OUTHIGH_MEANLEN_0 = 54.291666666666664
RUNLENGTH_OUTLOW_MAXLEN_0   = 222
RUNLENGTH_OUTLOW_NRUNS_0    = 46
RUNLENGTH_OUTLOW_MEANLEN_0  = 21.369565217391305
RUNLENGTH_MEDIAN_0          = 10.1099
RUNLENGTH_MAD_0             = 0.04938390000000082
RUNLENGTH_K_0               = 0.5

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -runlength k 0.5 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength k expr "1.0" (expr-sourced k; matches the k 1.0 result)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength k expr" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -runlength k expr "1.0"
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_0    = 323
RUNLENGTH_ABOVE_NRUNS_0     = 27
RUNLENGTH_ABOVE_MEANLEN_0   = 61.222222222222221
RUNLENGTH_BELOW_MAXLEN_0    = 311
RUNLENGTH_BELOW_NRUNS_0     = 23
RUNLENGTH_BELOW_MEANLEN_0   = 71.956521739130437
RUNLENGTH_OUTHIGH_MAXLEN_0  = 110
RUNLENGTH_OUTHIGH_NRUNS_0   = 44
RUNLENGTH_OUTHIGH_MEANLEN_0 = 16.681818181818183
RUNLENGTH_OUTLOW_MAXLEN_0   = 0
RUNLENGTH_OUTLOW_NRUNS_0    = 0
RUNLENGTH_OUTLOW_MEANLEN_0  = -nan
RUNLENGTH_MEDIAN_0          = 10.1099
RUNLENGTH_MAD_0             = 0.04938390000000082
RUNLENGTH_K_0               = 1

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -runlength k expr "1.0" > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength k 0 (band collapses to the median: OUTHIGH==ABOVE, OUTLOW==BELOW)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength k 0" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -runlength k 0
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_0    = 323
RUNLENGTH_ABOVE_NRUNS_0     = 27
RUNLENGTH_ABOVE_MEANLEN_0   = 61.222222222222221
RUNLENGTH_BELOW_MAXLEN_0    = 311
RUNLENGTH_BELOW_NRUNS_0     = 23
RUNLENGTH_BELOW_MEANLEN_0   = 71.956521739130437
RUNLENGTH_OUTHIGH_MAXLEN_0  = 323
RUNLENGTH_OUTHIGH_NRUNS_0   = 27
RUNLENGTH_OUTHIGH_MEANLEN_0 = 61.222222222222221
RUNLENGTH_OUTLOW_MAXLEN_0   = 311
RUNLENGTH_OUTLOW_NRUNS_0    = 23
RUNLENGTH_OUTLOW_MEANLEN_0  = 71.956521739130437
RUNLENGTH_MEDIAN_0          = 10.1099
RUNLENGTH_MAD_0             = 0.04938390000000082
RUNLENGTH_K_0               = 0

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -runlength k 0 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -runlength maskpoints (mask a time range via -expr; command index 1)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -runlength maskpoints" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/2 -oneline -expr 'm=(t>53726.0)' -runlength maskpoints m
EOF

cat > $goodout <<EOF
Name                        = EXAMPLES/2
RUNLENGTH_ABOVE_MAXLEN_1    = 323
RUNLENGTH_ABOVE_NRUNS_1     = 27
RUNLENGTH_ABOVE_MEANLEN_1   = 57.074074074074076
RUNLENGTH_BELOW_MAXLEN_1    = 311
RUNLENGTH_BELOW_NRUNS_1     = 26
RUNLENGTH_BELOW_MEANLEN_1   = 59.269230769230766
RUNLENGTH_OUTHIGH_MAXLEN_1  = 0
RUNLENGTH_OUTHIGH_NRUNS_1   = 0
RUNLENGTH_OUTHIGH_MEANLEN_1 = -nan
RUNLENGTH_OUTLOW_MAXLEN_1   = 0
RUNLENGTH_OUTLOW_NRUNS_1    = 0
RUNLENGTH_OUTLOW_MEANLEN_1  = -nan
RUNLENGTH_MEDIAN_1          = 10.1044
RUNLENGTH_MAD_1             = 0.043896800000000437
RUNLENGTH_K_1               = 3

EOF

$VARTOOLS -i EXAMPLES/2 -oneline -expr 'm=(t>53726.0)' -runlength maskpoints m > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -BLSFixPerDurTc with fixdepth (regression: the fixed-depth path used to
# register the BLSFixPerDurTc_Depth column twice and abort with
# "defined more than once in an -inputlcformat option").
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLSFixPerDurTc fixdepth" > /dev/stderr

cat > $testc <<EOF
./vartools -i EXAMPLES/3.transit -oneline -BLSFixPerDurTc period fix 2.12345 duration fix 0.1 Tc fix 53727.0 fixdepth fix 0.01 qgress fix 0.1 0 0 0
EOF

cat > $goodout <<EOF
Name                                  = EXAMPLES/3.transit
BLSFixPerDurTc_Period_0               =   2.12345
BLSFixPerDurTc_Duration_0             =   0.10000
BLSFixPerDurTc_Tc_0                   = 53727
BLSFixPerDurTc_Depth_0                =   0.01000
BLSFixPerDurTc_Qingress_0             =   0.10000
BLSFixPerDurTc_Qtran_0                =   0.04709
BLSFixPerDurTc_deltaChi2_0            = -287.64103
BLSFixPerDurTc_fraconenight_0         =   0.84688
BLSFixPerDurTc_Npointsintransit_0     =   107
BLSFixPerDurTc_Ntransits_0            =     2
BLSFixPerDurTc_Npointsbeforetransit_0 =   150
BLSFixPerDurTc_Npointsaftertransit_0  =    65
BLSFixPerDurTc_Rednoise_0             =   0.00180
BLSFixPerDurTc_Whitenoise_0           =   0.00522
BLSFixPerDurTc_SignaltoPinknoise_0    =   1.10967
BLSFixPerDurTc_MeanMag_0              =  10.16740

EOF

$VARTOOLS -i EXAMPLES/3.transit -oneline -BLSFixPerDurTc period fix 2.12345 duration fix 0.1 Tc fix 53727.0 fixdepth fix 0.01 qgress fix 0.1 0 0 0 > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -unstitch: undo a -stitch, restoring the original magnitudes.  Round-trip
# test reading the shifts from a file: the combined RMS is inflated by the
# inter-segment offset, drops after -stitch, and returns to the inflated value
# after -unstitch.  (Requires the stitch.so/unstitch.so user libraries.)
testnumber=$((testnumber+1))
echo "$testnumber. Testing -unstitch in_shifts_file round-trip" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -rms -stitch mag err mask lcnum median -rms -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt -rms -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
Mean_Mag_1                 =  10.26802
RMS_1                      =   0.15441
Expected_RMS_1             =   0.00102
Npoints_1                  =  6626
Stitch_NLCGroups_2         = 2
Stitch_NTimeGroups_2       = 1
Stitch_NFitParamsTotal_2   = 2
Mean_Mag_3                 =  10.11802
RMS_3                      =   0.03663
Expected_RMS_3             =   0.00102
Npoints_3                  =  6626
Unstitch_Npoints_shifted_4 = 6626
Mean_Mag_5                 =  10.26802
RMS_5                      =   0.15441
Expected_RMS_5             =   0.00102
Npoints_5                  =  6626

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -rms -stitch mag err mask lcnum median -rms -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -unstitch reading the shifts from the FITS header that -stitch wrote with
# add_shifts_fitsheader.  First -stitch writes a FITS light curve with SHFT*
# keywords; then -unstitch reads them back and restores the original RMS.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -unstitch fitsheader round-trip" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median add_shifts_fitsheader SHFT -o EXAMPLES/OUTDIR1 nameformat unstitch_test.fits allcols fits
./vartools -i EXAMPLES/OUTDIR1/unstitch_test.fits -inputlcformat 't:t,mag:mag,err:err,lcnum:lcnum:int' -rms -unstitch mag fitsheader SHFT lcnum -rms -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/OUTDIR1/unstitch_test.fits
Mean_Mag_0                 =  10.11802
RMS_0                      =   0.03663
Expected_RMS_0             =   0.00102
Npoints_0                  =  6626
Unstitch_Npoints_shifted_1 = 3313
Mean_Mag_2                 =  10.26802
RMS_2                      =   0.15441
Expected_RMS_2             =   0.00102
Npoints_2                  =  6626

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median add_shifts_fitsheader SHFT -o EXAMPLES/OUTDIR1 nameformat unstitch_test.fits allcols fits > /dev/null 2>&1 ; $VARTOOLS -i EXAMPLES/OUTDIR1/unstitch_test.fits -inputlcformat 't:t,mag:mag,err:err,lcnum:lcnum:int' -rms -unstitch mag fitsheader SHFT lcnum -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

rm -f EXAMPLES/OUTDIR1/unstitch_test.fits


# -unstitch with noshiftmasked: masked points are left unshifted, so fewer
# points receive a shift (here the masked segment-1 points are skipped).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -unstitch noshiftmasked" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=(lcnum<0.5)+(t>53726.0)' -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt maskpoints mask noshiftmasked -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
Unstitch_Npoints_shifted_1 = 6396

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=(lcnum<0.5)+(t>53726.0)' -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt maskpoints mask noshiftmasked -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# Same as above WITHOUT noshiftmasked: a masked point that matches a shift is
# still shifted, so all matched points are shifted.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -unstitch maskpoints (masked matched points still shifted)" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=(lcnum<0.5)+(t>53726.0)' -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt maskpoints mask -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
Unstitch_Npoints_shifted_1 = 6626

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=(lcnum<0.5)+(t>53726.0)' -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/shifts.txt maskpoints mask -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -stitch refmag: shift all groups to a reference magnitude.  Without
# groupbytime the median method puts every group's median on the reference
# value, so the combined median equals it.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -stitch refmag normalize" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median refmag fix 12.0 -stats mag median -oneline
EOF

cat > $goodout <<EOF
Name                     = EXAMPLES/2
Stitch_NLCGroups_1       = 2
Stitch_NTimeGroups_1     = 1
Stitch_NFitParamsTotal_1 = 2
STATS_mag_MEDIAN_2       = 12

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median refmag fix 12.0 -stats mag median -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout


# -stitch refmag round-trip with -unstitch: the reference group now carries a
# real shift, which is recorded and rolled back.  The mean moves to the
# reference value after stitching and back to the original after un-stitching.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -stitch refmag round-trip with -unstitch" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median refmag fix 12.0 shifts_file field star out_shifts_file EXAMPLES/OUTDIR1/refmag_shifts.txt -oneline
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -rms -stitch mag err mask lcnum median refmag fix 12.0 -rms -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/refmag_shifts.txt -rms -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/2
Mean_Mag_1                 =  10.26802
RMS_1                      =   0.15441
Expected_RMS_1             =   0.00102
Npoints_1                  =  6626
Stitch_NLCGroups_2         = 2
Stitch_NTimeGroups_2       = 1
Stitch_NFitParamsTotal_2   = 2
Mean_Mag_3                 =  12.00812
RMS_3                      =   0.03663
Expected_RMS_3             =   0.00102
Npoints_3                  =  6626
Unstitch_Npoints_shifted_4 = 6626
Mean_Mag_5                 =  10.26802
RMS_5                      =   0.15441
Expected_RMS_5             =   0.00102
Npoints_5                  =  6626

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum median refmag fix 12.0 shifts_file field star out_shifts_file EXAMPLES/OUTDIR1/refmag_shifts.txt -oneline > /dev/null 2>&1 ; $VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -rms -stitch mag err mask lcnum median refmag fix 12.0 -rms -unstitch mag in_shifts_file field star EXAMPLES/OUTDIR1/refmag_shifts.txt -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

rm -f EXAMPLES/OUTDIR1/refmag_shifts.txt


# -unstitch fitsheader after a poly stitch -- regression guard for the
# add_shifts_fitsheader keyword comment (the poly/harmseries methods used to
# write "variable number", which the -unstitch parser did not match).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -unstitch fitsheader after poly stitch" > /dev/stderr

cat > $testc <<EOF
./vartools -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum poly 2 add_shifts_fitsheader SHFT -o EXAMPLES/OUTDIR1 nameformat poly_ft.fits allcols fits
./vartools -i EXAMPLES/OUTDIR1/poly_ft.fits -inputlcformat 't:t,mag:mag,err:err,lcnum:lcnum:int' -rms -unstitch mag fitsheader SHFT lcnum -rms -oneline
EOF

cat > $goodout <<EOF
Name                       = EXAMPLES/OUTDIR1/poly_ft.fits
Mean_Mag_0                 =  10.11802
RMS_0                      =   0.03663
Expected_RMS_0             =   0.00102
Npoints_0                  =  6626
Unstitch_Npoints_shifted_1 = 3313
Mean_Mag_2                 =  10.26802
RMS_2                      =   0.15441
Expected_RMS_2             =   0.00102
Npoints_2                  =  6626

EOF

$VARTOOLS -l EXAMPLES/lc_list_unstitch combinelcs lcnumvar lcnum -inlistvars 'field:2:combinelc:string,star:3:string' -expr 'mask=mag*0+1' -stitch mag err mask lcnum poly 2 add_shifts_fitsheader SHFT -o EXAMPLES/OUTDIR1 nameformat poly_ft.fits allcols fits > /dev/null 2>&1 ; $VARTOOLS -i EXAMPLES/OUTDIR1/poly_ft.fits -inputlcformat 't:t,mag:mag,err:err,lcnum:lcnum:int' -rms -unstitch mag fitsheader SHFT lcnum -rms -oneline > $testout

lastcode=$?

if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

rm -f EXAMPLES/OUTDIR1/poly_ft.fits


# -BLS peak de-duplication (GetBLSDedupPeaks): with a fine "mergepeakdf transit"
# resolution the greedy peak collector could leave several reported peaks inside
# a single physical peak (and, with "reportharmonics", an inverted first-loop
# merge test reported near-identical periods separately).  Build a deterministic
# two-box-signal light curve with a portable MINSTD PRNG (P=17.11 d and P=12.37 d
# transits) that triggers the pathology, and require the reported peaks to be
# well separated in period -- before the fix the ~12.37 d signal was reported
# several times.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS mergepeakdf transit peak de-duplication" > /dev/stderr

synlc=`mktemp`
awk 'BEGIN{
  s=1;
  for(n=0;n<240;n++){
    s=(16807*s)%2147483647; if((s/2147483647.0)<0.75){
      s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
      for(k=0;k<m;k++){
        s=(16807*s)%2147483647; frac=(s/2147483647.0)*0.25;
        t=2458000.0+n+frac;
        s=(16807*s)%2147483647; g1=(s/2147483647.0);
        s=(16807*s)%2147483647; g2=(s/2147483647.0);
        mag=10.0+0.004*(g1+g2-1.0)*1.732;
        ph1=t/17.11; ph1=ph1-int(ph1); if(ph1>0.5)ph1-=1.0; if(ph1<-0.5)ph1+=1.0;
        if(ph1<0.02&&ph1>-0.02) mag+=0.030;
        ph2=t/12.37; ph2=ph2-int(ph2); if(ph2>0.5)ph2-=1.0; if(ph2<-0.5)ph2+=1.0;
        if(ph2<0.025&&ph2>-0.025) mag+=0.028;
        printf "%.5f %.6f 0.004\n", t, mag;
      }
    }
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic 2-box-signal LC> -ascii -oneline
    -BLS q 0.005 0.1 1.0 20.0 nf 20000 200 0 8 0 0 0 nobinnedrms mergepeakdf transit 3.0
(the 8 reported peaks must be pairwise separated in period; before the
GetBLSDedupPeaks fix the ~12.37 d signal was reported several times)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -BLS q 0.005 0.1 1.0 20.0 nf 20000 200 0 8 0 0 0 nobinnedrms mergepeakdf transit 3.0 \
> $testout
lastcode=$?

if (( $lastcode != 0 )) ; then
    cat > /dev/stderr <<EOF
Unit test exited with error code $lastcode for test number $testnumber
-BLS mergepeakdf transit de-duplication test failed to run.
EOF
    cat $testc > /dev/stderr
    rm -f $synlc
    exit 1
fi

minsep=`grep -E "BLS_Period_[0-9]+_0" $testout | awk '{n++; p[n]=$3} END{m=1e30; for(i=1;i<=n;i++)for(j=i+1;j<=n;j++){d=p[i]-p[j]; if(d<0)d=-d; if(d<m)m=d} if(n<2)m=1e30; printf "%.6f", m}'`
toosmall=`awk -v m="$minsep" 'BEGIN{print (m<0.1)?1:0}'`
if (( $toosmall == 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS mergepeakdf transit reported near-duplicate peaks: the minimum period
separation ${minsep} d is below the 0.1 d threshold, i.e. GetBLSDedupPeaks did
not remove duplicate detections of the same signal.  Reported peaks:
EOF
    grep -E "BLS_Period_[0-9]+_0" $testout > /dev/stderr
    rm -f $synlc
    exit 1
fi
rm -f $synlc



# -BLS local-maximum peak selection (IsBLSSpectrumLocalMax / GetBLSDedupPeaks):
# a reported peak must be a local maximum of the spectrum over +-Df, not a point
# on the sloping shoulder of a stronger peak.  Build a deterministic LC (portable
# MINSTD PRNG) with one strong, deep P=17.11 d transit -> a broad SR peak with
# shoulders -> and search with the fine resolution "mergepeakdf 0.1" (Df=0.1/T)
# so shoulder bins beyond Df survive the de-duplication.  Output the periodogram
# and require every reported peak to be the highest bin within +-Df of its
# frequency.  Before the fix such shoulder bins were reported as separate peaks.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS local-maximum peak selection (no shoulder peaks)" > /dev/stderr

synlc=$(mktemp)
pgdir=$(mktemp -d)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic strong single-transit LC> -ascii -header
    -BLS q 0.005 0.1 1.0 20.0 nf 20000 200 0 12 1 <pgdir>/ 0 0 nobinnedrms mergepeakdf 0.1
(with the fine mergepeakdf 0.1 resolution Df=0.1/T, shoulder bins beyond Df
survive the de-duplication; every reported peak must still be the highest
spectrum bin within +-Df of it;
before the IsBLSSpectrumLocalMax fix, shoulder bins were reported as peaks)
EOF

$VARTOOLS -i $synlc -ascii -header \
    -BLS q 0.005 0.1 1.0 20.0 nf 20000 200 0 12 1 $pgdir/ 0 0 nobinnedrms mergepeakdf 0.1 \
> $testout
lastcode=$?
if (( $lastcode != 0 )) ; then
    cat > /dev/stderr <<EOF
Unit test exited with error code $lastcode for test number $testnumber
-BLS local-maximum peak selection test failed to run.
EOF
    cat $testc > /dev/stderr
    rm -rf $synlc $pgdir
    exit 1
fi

blsfile=$pgdir/$(basename $synlc).bls
base=$(awk 'NR==1{mn=$1;mx=$1} {if($1<mn)mn=$1; if($1>mx)mx=$1} END{printf "%.6f", mx-mn}' $synlc)
Df=$(awk -v b="$base" 'BEGIN{printf "%.8f", 0.1/b}')
peakfreqs=$(awk 'NR==1{for(i=1;i<=NF;i++){n=$i;sub(/^#/,"",n);col[n]=i}} NR==2{for(k=1;k<=12;k++){p=$(col["BLS_Period_" k "_0"]); if(p>0)printf "%.10f ",1.0/p}}' $testout)
nviol=$(awk -v pf="$peakfreqs" -v Df="$Df" 'BEGIN{np=split(pf,PK," ")} /^#/{next} {m++; F[m]=1.0/$1; S[m]=$2} END{ v=0; for(i=1;i<=np;i++){ fp=PK[i]+0; bestd=1e30; sp=0; mx=-1e30; for(j=1;j<=m;j++){ d=F[j]-fp; if(d<0)d=-d; if(d<bestd){bestd=d;sp=S[j]} if(d<Df && S[j]>mx)mx=S[j] } if(mx>sp+1e-9 && mx>sp*1.0001) v++ } print v }' $blsfile)
if (( $nviol != 0 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS reported $nviol peak(s) that are not local maxima of the spectrum within
+-1/T; a shoulder of a stronger peak was reported instead of being rejected by
the IsBLSSpectrumLocalMax local-maximum test.  Reported peaks:
EOF
    grep -E "BLS_Period_[0-9]+_0" $testout > /dev/stderr
    rm -rf $synlc $pgdir
    exit 1
fi
rm -rf $synlc $pgdir



# Period-finder de-duplication (GetPeriodogramDedupPeaks): AoV, AoV_harm, PDM and
# FTP refine each collected peak with a fine-tune scan and a period-multiple
# "double-check" that corrects a peak found at a harmonic onto its stronger
# fundamental; applied to every reported peak with no de-duplication after, this
# collapses all of one signal's harmonics onto the fundamental so the same signal
# is reported many times.  Build a deterministic strong-single-transit LC (portable
# MINSTD PRNG) and require each finder's reported peaks to be pairwise distinct
# (no two within the Rayleigh resolution 1/T).  Before the fix, all ten peaks land
# on the one signal.
testnumber=$((testnumber+1))
echo "$testnumber. Testing period-finder peak de-duplication (-aov/-aov_harm/-PDM/-FTP)" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

base=$(awk 'NR==1{mn=$1;mx=$1} {if($1<mn)mn=$1; if($1>mx)mx=$1} END{printf "%.6f", mx-mn}' $synlc)

# count reported peaks that fall within 1/T of another (a duplicate detection)
finder_dups() { grep -E "_?Period_[0-9]+_0" $testout > /dev/null 2>&1
  awk -v b="$base" 'NR==1{for(i=1;i<=NF;i++){h=$i; sub(/^#/,"",h); if(h ~ /_?Period_[0-9]+_0$/ && h !~ /invtransit/) col[++n]=i}}
     NR==2{ m=0; for(k=1;k<=n;k++){v=$(col[k]); if(v+0>0){m++; P[m]=v}}
       d=0; for(i=1;i<=m;i++)for(j=i+1;j<=m;j++){f=1.0/P[i]-1.0/P[j]; if(f<0)f=-f; if(f<1.0/b)d++}
       print d }' $testout; }

fail_finder() {
  cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
$1 reported $2 within-1/T duplicate peak pair(s); GetPeriodogramDedupPeaks did
not remove duplicate detections of the same signal.  Reported peaks:
EOF
  grep -E "Period_[0-9]+_0" $testout > /dev/stderr
  rm -f $synlc
  exit 1
}

$VARTOOLS -i $synlc -ascii -header -aov Nbin 8 1.0 20.0 0.1 0.01 10 0 > $testout 2>/dev/null
nd=$(finder_dups); if (( $nd != 0 )); then fail_finder "-aov" $nd; fi

$VARTOOLS -i $synlc -ascii -header -aov_harm 1 1.0 20.0 0.1 0.01 10 0 > $testout 2>/dev/null
nd=$(finder_dups); if (( $nd != 0 )); then fail_finder "-aov_harm" $nd; fi

$VARTOOLS -i $synlc -ascii -header -PDM step 1.0 20.0 0.1 0.01 10 0 > $testout 2>/dev/null
nd=$(finder_dups); if (( $nd != 0 )); then fail_finder "-PDM" $nd; fi

$VARTOOLS -i $synlc -ascii -header -FTP fitlc $synlc ascii 1 2 3 2 12.0 1.0 20.0 0.1 0.01 10 0 > $testout 2>/dev/null
nd=$(finder_dups); if (( $nd != 0 )); then fail_finder "-FTP" $nd; fi

rm -f $synlc


testnumber=$((testnumber+1))
echo "$testnumber. Testing period-finder reportharmonics option (-aov/-aov_harm/-PDM/-FTP)" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

base=$(awk 'NR==1{mn=$1;mx=$1} {if($1<mn)mn=$1; if($1>mx)mx=$1} END{printf "%.6f", mx-mn}' $synlc)

# Is any reported peak within 1/T of the P/2 sub-harmonic (17.11/2 = 8.555 d)?
# By default that harmonic is collapsed onto the 17.11 d fundamental and not
# reported; with "reportharmonics" it should appear as its own peak.
half_present() {
  awk -v P=8.555 -v b="$base" 'NR==1{for(i=1;i<=NF;i++){h=$i; sub(/^#/,"",h); if(h ~ /_?Period_[0-9]+_0$/) col[++n]=i}}
     NR==2{ r=0; for(k=1;k<=n;k++){v=$(col[k]); if(v+0>0){f=1.0/v-1.0/P; if(f<0)f=-f; if(f<1.0/b) r=1}} print r }' $testout
}

fail_reportharm() {
  cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
$1 reportharmonics: P/2 sub-harmonic (8.555 d) of the 17.11 d signal was
present-by-default=$2 (expected 0) and present-with-reportharmonics=$3 (expected 1).
EOF
  rm -f $synlc
  exit 1
}

check_reportharm() { # name cmd...
  local nm="$1"; shift
  $VARTOOLS -i $synlc -ascii -header "$@" > $testout 2>/dev/null
  local off=$(half_present)
  $VARTOOLS -i $synlc -ascii -header "$@" reportharmonics > $testout 2>/dev/null
  local on=$(half_present)
  if (( off != 0 || on != 1 )); then fail_reportharm "$nm" "$off" "$on"; fi
}

check_reportharm "-aov"      -aov Nbin 8 1.0 20.0 0.1 0.01 10 0
check_reportharm "-aov_harm" -aov_harm 2 1.0 20.0 0.1 0.01 10 0
check_reportharm "-PDM"      -PDM step 1.0 20.0 0.1 0.01 10 0
check_reportharm "-FTP"      -FTP fitlc $synlc ascii 1 2 3 2 12.0 1.0 20.0 0.1 0.01 10 0

rm -f $synlc


# FITS NULL/NaN row handling: by default a row that is NULL/NaN in a read
# column is kept (the NaN is read in), so the mean over all 10 times is 5.5;
# with -fitsdropnan the two NaN rows (t=3,7) are dropped and the mean is 5.625.
testnumber=$((testnumber+1))
echo "$testnumber. Testing FITS NaN default-keep and -fitsdropnan" > /dev/stderr

awk 'BEGIN{for(t=1;t<=10;t++){x=(t==3||t==7)?"nan":t; printf "%d %f %s\n", t, 10+t, x}}' > EXAMPLES/OUTDIR1/nanlc_fitsdropnan.txt

cat > $testc <<EOF
./vartools -i EXAMPLES/OUTDIR1/nanlc_fitsdropnan.txt -inputlcformat t:1,mag:2,x:3 -o EXAMPLES/OUTDIR1/nan_fitsdropnan.fits allcols fits
./vartools -i EXAMPLES/OUTDIR1/nan_fitsdropnan.fits -inputlcformat t:t,mag:mag,x:x -stats t mean -oneline
./vartools -i EXAMPLES/OUTDIR1/nan_fitsdropnan.fits -inputlcformat t:t,mag:mag,x:x -fitsdropnan -stats t mean -oneline
EOF

cat > $goodout <<EOF
Name           = EXAMPLES/OUTDIR1/nan_fitsdropnan.fits
STATS_t_MEAN_0 = 5.5

Name           = EXAMPLES/OUTDIR1/nan_fitsdropnan.fits
STATS_t_MEAN_0 = 5.625

EOF

$VARTOOLS -i EXAMPLES/OUTDIR1/nanlc_fitsdropnan.txt -inputlcformat t:1,mag:2,x:3 -o EXAMPLES/OUTDIR1/nan_fitsdropnan.fits allcols fits > /dev/null 2>&1
( $VARTOOLS -i EXAMPLES/OUTDIR1/nan_fitsdropnan.fits -inputlcformat t:t,mag:mag,x:x -stats t mean -oneline ; $VARTOOLS -i EXAMPLES/OUTDIR1/nan_fitsdropnan.fits -inputlcformat t:t,mag:mag,x:x -fitsdropnan -stats t mean -oneline ) > $testout 2>/dev/null

lastcode=$?
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

CompareOutput $testnumber $testc $testout $goodout

rm -f EXAMPLES/OUTDIR1/nan_fitsdropnan.fits EXAMPLES/OUTDIR1/nanlc_fitsdropnan.txt


# -BLS optimal-mode (eebls_rad) peak selection + harmonic de-duplication.
# Deterministic single P=17.11 d box transit (portable MINSTD PRNG).  Folding a
# transit at its true period gives the strongest BLS power, so the fundamental
# ~17.1 d is the global spectrum maximum; folding at P/2 ~ 8.56 d stacks every
# transit at one phase too, giving a weaker subharmonic peak.  In the default
# (harmonic-aware) mode SelectBLSPeaks must report the fundamental as peak 1 and
# SUPPRESS the weaker P/2 subharmonic.  Expectations are derived from the
# injected period and the raw periodogram, independent of the selection code.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS optimal-mode peak selection + harmonic de-duplication" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic P=17.11 d box-transit LC> -ascii -oneline
    -BLS density 1.0 0.5 2.0 1.0 20.0 optimal 0.1 200 0 15 0 0 0 nobinnedrms
(peak 1 must be the fundamental ~17.1 d; the P/2 ~8.56 d subharmonic must be
absent -- suppressed as a harmonic of the stronger fundamental)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -BLS density 1.0 0.5 2.0 1.0 20.0 optimal 0.1 200 0 15 0 0 0 nobinnedrms > $testout
lastcode=$?
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

p1=$(awk -F'=' '/BLS_Period_1_0 /{print $2+0; exit}' $testout)
p1ok=$(awk -v p="$p1" 'BEGIN{print (p>16.9 && p<17.4)?1:0}')
nsub=$(awk -F'=' '/BLS_Period_[0-9]+_0 /{p=$2+0; if(p>8.4&&p<8.7)n++} END{print n+0}' $testout)
if (( $p1ok != 1 || $nsub != 0 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS optimal-mode selection wrong: strongest peak BLS_Period_1=${p1} d (expected
the ~17.1 d fundamental in [16.9,17.4]) and ${nsub} reported peak(s) fell in the
P/2 subharmonic window [8.4,8.7] d (expected 0 -- it should be suppressed).
EOF
    grep -E "BLS_Period_[0-9]+_0 " $testout > /dev/stderr
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -BLS optimal-mode reportharmonics: the P/2 ~8.56 d subharmonic of the 17.11 d
# transit is suppressed by default (collapsed onto the fundamental) but reported
# as its own peak when reportharmonics is given.  Same deterministic LC; the
# subharmonic window is P/2 of the injected period.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS optimal-mode reportharmonics subharmonic" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic P=17.11 d box-transit LC> -ascii -oneline
    -BLS density 1.0 0.5 2.0 1.0 20.0 optimal 0.1 200 0 15 0 0 0 nobinnedrms [reportharmonics]
(the P/2 ~8.56 d subharmonic must be ABSENT by default and PRESENT with
reportharmonics)
EOF

sub_def=$($VARTOOLS -i $synlc -ascii -oneline \
    -BLS density 1.0 0.5 2.0 1.0 20.0 optimal 0.1 200 0 15 0 0 0 nobinnedrms 2>/dev/null \
    | awk -F'=' '/BLS_Period_[0-9]+_0 /{p=$2+0; if(p>8.4&&p<8.7)n++} END{print n+0}')
sub_rh=$($VARTOOLS -i $synlc -ascii -oneline \
    -BLS density 1.0 0.5 2.0 1.0 20.0 optimal 0.1 200 0 15 0 0 0 nobinnedrms reportharmonics 2>/dev/null \
    | awk -F'=' '/BLS_Period_[0-9]+_0 /{p=$2+0; if(p>8.4&&p<8.7)n++} END{print n+0}')
if (( $sub_def != 0 || $sub_rh < 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS optimal-mode reportharmonics wrong: P/2 subharmonic count in [8.4,8.7] d was
${sub_def} by default (expected 0) and ${sub_rh} with reportharmonics (expected >=1).
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -BLS with an unphysical q >= 1 (qmax 1.5) plus extraparams used to overrun the
# phase-binned y[]/ibi[] arrays (sized 2*nb): the transit-width "wrap" extension
# runs to nb+kma with kma = q*nb+1, so q >= 1 gives nb+kma > 2*nb and corrupted
# the heap -- crashing in the extraparams pink-noise step.  The transit width is
# now clamped to kma <= nb-1 (q < 1), as the radius-mode BLS already did.  Expect
# a clean run reporting a finite, in-range period for the injected ~17.1 d signal.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS q>=1 extraparams (no transit-width array overflow)" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ s=1;
  for(n=0;n<240;n++){ s=(16807*s)%2147483647; if((s/2147483647.0)<0.8){
    s=(16807*s)%2147483647; m=3+int((s/2147483647.0)*5);
    for(k=0;k<m;k++){ s=(16807*s)%2147483647; t=2458000.0+n+(s/2147483647.0)*0.25;
      s=(16807*s)%2147483647; g1=(s/2147483647.0); s=(16807*s)%2147483647; g2=(s/2147483647.0);
      mag=10.0+0.004*(g1+g2-1.0)*1.732;
      ph=t/17.11; ph=ph-int(ph); if(ph>0.5)ph-=1.0; if(ph<-0.5)ph+=1.0;
      if(ph<0.03&&ph>-0.03) mag+=0.05;
      printf "%.5f %.6f 0.004\n", t, mag; } } }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic P=17.11 d box-transit LC> -ascii -oneline
    -BLS q 0.01 1.5 1.0 20.0 nf 1000 200 0 3 0 0 0 extraparams fittrap nobinnedrms
(qmax=1.5 is unphysical; the transit width must be clamped so the run completes
without a heap overflow and reports a finite in-range period)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -BLS q 0.01 1.5 1.0 20.0 nf 1000 200 0 3 0 0 0 extraparams fittrap nobinnedrms > $testout
lastcode=$?
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi

p1=$(awk -F'=' '/BLS_Period_1_0 /{print $2+0; exit}' $testout)
p1ok=$(awk -v p="$p1" 'BEGIN{print (p>0.0 && p<=20.0)?1:0}')
if (( $p1ok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS q>=1 run did not report a finite in-range period (BLS_Period_1=${p1} d,
expected a positive value <= 20 d, i.e. no crash/garbage from the clamp).
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -BLS finite-spectrum guard: a light curve that folds entirely into a
# sub-half-phase block at the shortest trial period makes a trial transit box
# cover essentially all the weight, so the in-transit fraction r -> 1 and the
# BLS statistic SR = s^2/(r*(1-r)) diverged to +inf; with "nobinnedrms" that one
# inf poisoned the global normalization and the ENTIRE spectrum came back NaN.
# SR is now computed only for r < 1 (0 otherwise) and the normalization guards a
# zero stddev, so the periodogram must be fully finite.  Deterministic LC
# (portable MINSTD PRNG): every point falls in phase [0,0.25] of P = 2 d.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -BLS finite spectrum when a box holds all the weight (r->1)" > /dev/stderr

synlc=$(mktemp)
pgdir=$(mktemp -d)
awk 'BEGIN{ s=1;
  for(n=0;n<120;n++){
    for(k=0;k<5;k++){
      s=(16807*s)%2147483647; u=(s/2147483647.0)*0.5;
      s=(16807*s)%2147483647; g=(s/2147483647.0);
      printf "%.6f %.6f 0.004\n", 2458000.0+2.0*n+u, 10.0+0.004*(g-0.5);
    }
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <deterministic LC folding into phase [0,0.25] at P=2 d> -ascii -oneline
    -inlistvars T:0:double -stats t min,max -expr 'T=(STATS_t_MAX_0-STATS_t_MIN_0)/2.0'
    -BLS q 0.4 0.6 2.0 var T nf 5000 10 0 3 1 <pgdir> 0 0 nobinnedrms
(the output periodogram must be entirely finite; before the r<1 guard every bin
was NaN -- a box held all the weight and the inf poisoned the nobinnedrms norm)
EOF

$VARTOOLS -i $synlc -ascii -oneline -inlistvars T:0:double -stats t min,max \
    -expr 'T=(STATS_t_MAX_0-STATS_t_MIN_0)/2.0' \
    -BLS q 0.4 0.6 2.0 var T nf 5000 10 0 3 1 $pgdir/ 0 0 nobinnedrms > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
blsfile=$pgdir/$(basename $synlc).bls
nnan=$(awk 'NR>1{ if($2=="nan"||$2=="-nan"||$3=="nan"||$3=="-nan"||$2+0!=$2+0||$3+0!=$3+0) n++ } END{print n+0}' "$blsfile")
nrow=$(awk 'NR>1{t++} END{print t+0}' "$blsfile")
if (( $nnan != 0 || $nrow < 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-BLS spectrum was not finite: ${nnan} of ${nrow} periodogram rows are NaN
(expected 0 -- the r>=1 box statistic and the zero-stddev normalization must be
guarded so a degenerate fold yields SR=0, not a NaN spectrum).
EOF
    rm -rf $synlc $pgdir
    exit 1
fi
rm -rf $synlc $pgdir



# -harmonicfilter subharmonic order: for Nsubharm >= 2, subharmonic k must
# correspond to period (k+2)*P (Subharm_2 = 2P, Subharm_3 = 3P), not reversed.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -harmonicfilter subharmonic coefficient labeling" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  P=1.37; twopi=6.283185307179586;
  for(i=0;i<400;i++){
    t=100.0+30.0*i/400.0; w=twopi*t/P;
    m=12.0+0.1*sin(w)+0.04*sin(w/2.0)+0.01*cos(w/3.0);
    printf "%.6f %.6f 0.001\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <400-pt LC with 0.04*sin(w/2) + 0.01*cos(w/3)> -ascii -oneline
    -harmonicfilter fix 1 1.37 0 2 0 fitonly outampphase
(Subharm_2 amplitude must be ~0.04 and Subharm_3 amplitude ~0.01, not swapped)
EOF

$VARTOOLS -i $synlc -ascii -oneline -harmonicfilter fix 1 1.37 0 2 0 fitonly outampphase > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
a2=$(awk -F'=' '/HarmonicFilter_Per1_Subharm_Amp_2_0/{print $2+0; exit}' $testout)
a3=$(awk -F'=' '/HarmonicFilter_Per1_Subharm_Amp_3_0/{print $2+0; exit}' $testout)
shok=$(awk -v a2="$a2" -v a3="$a3" 'BEGIN{ print (a2 > 0.035 && a2 < 0.045 && a3 > 0.005 && a3 < 0.015)?1:0 }')
if (( $shok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-harmonicfilter subharmonic amplitudes swapped: Subharm_2=${a2} (expected ~0.04), Subharm_3=${a3} (expected ~0.01)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -harmonicfilter peak-to-peak Amplitude with subharmonics: must scan the full
# repeat period lcm(2..Nsubharm+1), not just one fundamental cycle.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -harmonicfilter peak-to-peak amplitude with subharmonics" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  P=1.37; twopi=6.283185307179586;
  for(i=0;i<400;i++){
    t=100.0+30.0*i/400.0; w=twopi*t/P;
    m=12.0+0.1*sin(w)+0.05*cos(w)+0.03*sin(2.0*w+0.4)+0.02*cos(3.0*w)+0.04*sin(w/2.0)+0.01*cos(w/3.0);
    printf "%.6f %.6f 0.001\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <400-pt multi-harmonic + subharmonic LC> -ascii -oneline
    -harmonicfilter fix 1 1.37 2 2 0 fitonly
(Killharm_Per1_Amplitude_0 must be ~0.300 over 6 periods, not ~0.244 over 1 period)
EOF

$VARTOOLS -i $synlc -ascii -oneline -harmonicfilter fix 1 1.37 2 2 0 fitonly > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
amp=$(awk -F'=' '/HarmonicFilter_Per1_Amplitude_0/{print $2+0; exit}' $testout)
ampok=$(awk -v a="$amp" 'BEGIN{ print (a > 0.295 && a < 0.305)?1:0 }')
if (( $ampok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-harmonicfilter Amplitude = ${amp} (expected ~0.300 across lcm(2,3)=6 cycles)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -Injectharm subharmonics must be injected at periods 2P, 3P, ... (i + 2),
# not P, 2P, ... (which added the first subharmonic onto the fundamental).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injectharm subharmonic periods (2P, 3P)" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<600;i++) printf "%.6f 10.0 0.001\n", 20.0*i/600.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat LC> -ascii -oneline
    -Injectharm fix 1.37 0 ampfix 0.1 phasefix 0.2 2 ampfix 0.04 phasefix 0.3 ampfix 0.02 phasefix 0.05 0
    -harmonicfilter fix 1 1.37 0 2 0 fitonly outampphase
(fundamental amp ~0.10, Subharm_2 ~0.04, Subharm_3 ~0.02)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -Injectharm fix 1.37 0 ampfix 0.1 phasefix 0.2 2 ampfix 0.04 phasefix 0.3 ampfix 0.02 phasefix 0.05 0 \
    -harmonicfilter fix 1 1.37 0 2 0 fitonly outampphase > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
a1=$(awk -F'=' '/HarmonicFilter_Per1_Fundamental_Amp_1/{print $2+0; exit}' $testout)
a2=$(awk -F'=' '/HarmonicFilter_Per1_Subharm_Amp_2_1/{print $2+0; exit}' $testout)
a3=$(awk -F'=' '/HarmonicFilter_Per1_Subharm_Amp_3_1/{print $2+0; exit}' $testout)
ihok=$(awk -v a1="$a1" -v a2="$a2" -v a3="$a3" 'BEGIN{
    d1=a1-0.1; if(d1<0)d1=-d1; d2=a2-0.04; if(d2<0)d2=-d2; d3=a3-0.02; if(d3<0)d3=-d3;
    print (d1 < 1e-3 && d2 < 1e-3 && d3 < 1e-3)?1:0 }')
if (( $ihok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-Injectharm subharmonics wrong: fund=${a1} (exp 0.1), sub2=${a2} (exp 0.04), sub3=${a3} (exp 0.02)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -Injectharm lograndfreq: must draw from [minf, maxf], not uninitialized
# minp/maxp (which yielded NaN periods).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injectharm lograndfreq period generation" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<200;i++) printf "%.6f 10.0 0.001\n", 20.0*i/200.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat LC> -ascii -oneline -randseed 1 -Injectharm lograndfreq 0.5 2.0 0 ampfix 0.1 phasefix 0 0 0
(Injectharm_Period_0 must be finite and in [0.5, 2.0])
EOF

$VARTOOLS -i $synlc -ascii -oneline -randseed 1 -Injectharm lograndfreq 0.5 2.0 0 ampfix 0.1 phasefix 0 0 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
per=$(awk -F'=' '/Injectharm_Period_0/{gsub(/ /,"",$2); print $2; exit}' $testout)
perok=$(awk -v p="$per" 'BEGIN{ print (p!="nan" && p!="-nan" && p+0 >= 0.5 && p+0 <= 2.0)?1:0 }')
if (( $perok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-Injectharm lograndfreq gave Injectharm_Period_0 = ${per} (expected finite in [0.5, 2.0])
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -Injecttransit hk with negative fixed k and hrand: must take log(fabs(k))
# so the drawn h and injected model are finite rather than NaN.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injecttransit hk hrand with negative kfix" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<200;i++) printf "%.6f 10.0 0.001\n", 20.0*i/200.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat LC> -ascii -oneline -randseed 1
    -Injecttransit Pfix 3.3 Rpfix 1 Mpfix 1 phasefix 0 sinifix 0.9995
        hk hrand kfix -0.2 Mstarfix 1 Rstarfix 1 quad ldfix 0.3 0.2 0
(drawn h/e column must be finite, not nan)
EOF

$VARTOOLS -i $synlc -ascii -oneline -randseed 1 \
    -Injecttransit Pfix 3.3 Rpfix 1 Mpfix 1 phasefix 0 sinifix 0.9995 \
    hk hrand kfix -0.2 Mstarfix 1 Rstarfix 1 quad ldfix 0.3 0.2 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
hval=$(awk -F'=' '/Injecttransit_(e|h)_0/{gsub(/ /,"",$2); print $2; exit}' $testout)
hok=$(awk -v v="$hval" 'BEGIN{ print (v!="nan" && v!="-nan" && v+0 > -1.0 && v+0 < 1.0)?1:0 }')
if (( $hok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-Injecttransit hk hrand kfix -0.2 produced ${hval} (expected finite in (-1, 1))
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -Injecttransit column labels: eomega mode (eomegatype==0) must label columns
# Injecttransit_e and Injecttransit_omega, and hk mode (eomegatype==1) h and k.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -Injecttransit e/omega vs h/k output column labels" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<100;i++) printf "%.6f 10.0 0.001\n", 10.0*i/100.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat LC> -ascii -oneline -Injecttransit Pfix 3.3 Rpfix 1 Mpfix 1 phasefix 0 sinifix 0.9995
    eomega efix 0.5 ofix 200 Mstarfix 1 Rstarfix 1 quad ldfix 0.3 0.2 0
(must report Injecttransit_e_0 = 0.5 and Injecttransit_omega_0 = 200, not h/k)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -Injecttransit Pfix 3.3 Rpfix 1 Mpfix 1 phasefix 0 sinifix 0.9995 \
    eomega efix 0.5 ofix 200 Mstarfix 1 Rstarfix 1 quad ldfix 0.3 0.2 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
hase=$(grep -c 'Injecttransit_e_0' $testout)
hasw=$(grep -c 'Injecttransit_omega_0' $testout)
if (( $hase != 1 || $hasw != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-Injecttransit eomega did not emit Injecttransit_e_0 / Injecttransit_omega_0 columns
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -MandelAgolTransit eccentric b <-> i conversion: at conjunction (nu=pi/2-w),
# b = (a/R*) cos(i) (1-e^2)/(1+e sin(w)); fixing i=87 deg with e=0.3, w=90 or
# w=200 must round-trip inc=87.0 and match the analytic impact parameter.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -MandelAgolTransit eccentric b <-> i conversion" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<200;i++) printf "%.6f 10.0 0.001\n", 2459000.0+10.0*i/200.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat LC> -ascii -oneline -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0.3 90 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0
./vartools -i <flat LC> -ascii -oneline -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0.3 200 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0
(output inc must be 87.0 in both cases, not 90.0 or 95.1, and bimpact must use 1+e*sin(omega))
EOF

$VARTOOLS -i $synlc -ascii -oneline -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0.3 90 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
inc90=$(awk -F'=' '/MandelAgolTransit_inc_0/{print $2+0; exit}' $testout)
b90=$(awk -F'=' '/MandelAgolTransit_bimpact_0/{print $2+0; exit}' $testout)

$VARTOOLS -i $synlc -ascii -oneline -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0.3 200 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
inc200=$(awk -F'=' '/MandelAgolTransit_inc_0/{print $2+0; exit}' $testout)
b200=$(awk -F'=' '/MandelAgolTransit_bimpact_0/{print $2+0; exit}' $testout)

maok=$(awk -v i1="$inc90" -v b1="$b90" -v i2="$inc200" -v b2="$b200" 'BEGIN{
    pi=3.141592653589793;
    eb1=8.0*cos(87.0*pi/180.0)*(1.0-0.09)/(1.0+0.3*sin(90.0*pi/180.0));
    eb2=8.0*cos(87.0*pi/180.0)*(1.0-0.09)/(1.0+0.3*sin(200.0*pi/180.0));
    d1=i1-87.0; if(d1<0)d1=-d1; d2=i2-87.0; if(d2<0)d2=-d2;
    db1=b1-eb1; if(db1<0)db1=-db1; db2=b2-eb2; if(db2<0)db2=-db2;
    print (d1 < 1e-3 && d2 < 1e-3 && db1 < 1e-3 && db2 < 1e-3)?1:0 }')
if (( $maok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-MandelAgolTransit eccentric b<->i wrong: w=90 inc=${inc90} b=${b90}; w=200 inc=${inc200} b=${b200}
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -MandelAgolTransit correctlc: meanval1 /= meanval2 must happen after the loop
# over points so the corrected light curve preserves its mean magnitude.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -MandelAgolTransit correctlc preserves mean magnitude" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<300;i++) printf "%.6f 10.0 0.001\n", 2459000.0+10.0*i/300.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <flat mag=10 LC> -ascii -oneline
    -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0 0 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 1 0
    -stats mag mean
(corrected light curve mean magnitude must remain ~10.0, not ~0.003)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0 0 10 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 1 0 \
    -stats mag mean > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
mmean=$(awk -F'=' '/STATS_mag_MEAN_1/{print $2+0; exit}' $testout)
mok=$(awk -v m="$mmean" 'BEGIN{ d=m-10.0; if(d<0)d=-d; print (d < 0.05)?1:0 }')
if (( $mok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-MandelAgolTransit correctlc lost mean level: STATS_mag_MEAN_1 = ${mmean} (expected ~10.0)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -MandelAgolTransit automatic out-of-transit magnitude (mconst < 0): *mconst
# must be zeroed before accumulating the average, avoiding an mconst0/N bias.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -MandelAgolTransit unbiased automatic mconst" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<100;i++) printf "%.6f 10.0 0.001\n", 2459000.0+10.0*i/100.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <100-pt flat mag=10 LC> -ascii -oneline
    -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0 0 -1 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0
(MandelAgolTransit_mconst_0 must be 10.0, not 9.99)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -MandelAgolTransit 3.3 2459001.2 0.1 8 i 87 0 0 -1 quad 0.4 0.2 0 0 0 0 0 0 0 0 0 0 0 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
mc=$(awk -F'=' '/MandelAgolTransit_mconst_0/{print $2+0; exit}' $testout)
mcok=$(awk -v m="$mc" 'BEGIN{ d=m-10.0; if(d<0)d=-d; print (d < 1e-4)?1:0 }')
if (( $mcok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-MandelAgolTransit automatic mconst biased: ${mc} (expected 10.0)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -microlens output column Microlens_u0 must bind to MicroLens->u0, not f0.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -microlens Microlens_u0 column outputs u0 rather than f0" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  for(i=0;i<300;i++){
    t=2459000.0+30.0*i/300.0;
    u=sqrt(0.3*0.3+((t-2459015.0)/5.0)^2);
    A=(u*u+2.0)/(u*sqrt(u*u+4.0));
    m=15.0-2.5*log(1.0+0.7*(A-1.0))/log(10.0);
    printf "%.6f %.6f 0.005\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <300-pt microlens LC with u0=0.3> -ascii -oneline -microlens f0 auto f1 auto u0 auto t0 auto tmax auto
(Microlens_u0_0 must recover ~0.30 and not equal Microlens_f0_0)
EOF

$VARTOOLS -i $synlc -ascii -oneline -microlens f0 auto f1 auto u0 auto t0 auto tmax auto > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
u0=$(awk -F'=' '/Microlens_u0_0/{print $2+0; exit}' $testout)
f0=$(awk -F'=' '/Microlens_f0_0/{print $2+0; exit}' $testout)
mlok=$(awk -v u="$u0" -v f="$f0" 'BEGIN{ du=u-0.3; if(du<0)du=-du; df=u-f; if(df<0)df=-df; print (du < 0.05 && df > 0.01)?1:0 }')
if (( $mlok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-microlens Microlens_u0_0 = ${u0}, Microlens_f0_0 = ${f0} (expected u0 ~ 0.30 != f0)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -microlens correctlc: meanval1 /= meanval2 must occur outside the loop so
# correctlc preserves the baseline magnitude (~15.0 rather than ~0.05).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -microlens correctlc preserves baseline magnitude" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  for(i=0;i<300;i++){
    t=2459000.0+30.0*i/300.0;
    u=sqrt(0.3*0.3+((t-2459015.0)/5.0)^2);
    A=(u*u+2.0)/(u*sqrt(u*u+4.0));
    m=15.0-2.5*log(1.0+0.7*(A-1.0))/log(10.0);
    printf "%.6f %.6f 0.005\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <300-pt microlens LC at mag=15> -ascii -oneline
    -microlens f0 auto f1 auto u0 auto t0 auto tmax auto correctlc -stats mag mean
(corrected light curve mean magnitude must remain ~14.7-15.0, not ~0.05)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -microlens f0 auto f1 auto u0 auto t0 auto tmax auto correctlc -stats mag mean > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
mmean=$(awk -F'=' '/STATS_mag_MEAN_1/{print $2+0; exit}' $testout)
mlok=$(awk -v m="$mmean" 'BEGIN{ print (m > 14.0 && m < 16.0)?1:0 }')
if (( $mlok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-microlens correctlc lost mean level: STATS_mag_MEAN_1 = ${mmean} (expected ~14.8)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -SoftenedTransit fitmconst = 0: must subtract the constant mconst directly
# instead of reading uninitialized columns 0..1 of Design_Matrix.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -SoftenedTransit with fitmconst = 0" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  for(i=0;i<500;i++){
    t=2459000.0+10.0*i/500.0;
    ph=(t-2459001.2)/3.3; ph=ph-int(ph); if(ph>0.5)ph-=1; if(ph<-0.5)ph+=1;
    dip=(ph>-0.02 && ph<0.02)?0.012:0.0;
    printf "%.6f %.6f 0.001\n", t, 10.0+dip;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <500-pt transit LC at mag=10, depth=0.012> -ascii -oneline
    -SoftenedTransit 3.3 2459001.2 0.13 0.01 10.0 5.0 0 1 1 1 0 0 0 0
(fitted delta must be ~0.012 and chi2/dof < 50, not delta ~ 10 and chi2 ~ 1e5)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -SoftenedTransit 3.3 2459001.2 0.13 0.01 10.0 5.0 0 1 1 1 0 0 0 0 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
delta=$(awk -F'=' '/SoftenedTransit_delta_0/{print $2+0; exit}' $testout)
chi2=$(awk -F'=' '/SoftenedTransit_chi2perdof_0/{print $2+0; exit}' $testout)
stok=$(awk -v d="$delta" -v c="$chi2" 'BEGIN{ print (d > 0.005 && d < 0.025 && c < 50.0)?1:0 }')
if (( $stok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-SoftenedTransit fitmconst=0 wrong: delta=${delta}, chi2perdof=${chi2}
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -nonlinfit mcmc differential-evolution proposal: inner jitter loop must not
# overwrite partner chain index j, otherwise posterior widths are inflated up to
# ~35% (tested against a Gaussian model with known Fisher covariance).
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit mcmc differential-evolution posterior width" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  s=11;
  for(i=0;i<300;i++){
    t=10.0*i/300.0;
    s=(16807*s)%2147483647; g1=s/2147483647.0;
    s=(16807*s)%2147483647; g2=s/2147483647.0;
    m=10.0+0.3*exp(-(t-5.0)^2/(2.0*0.5*0.5))+0.01*(g1+g2-1.0)*1.732;
    printf "%.6f %.6f 0.01\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <300-pt Gaussian LC> -ascii -oneline -randseed 1
    -nonlinfit 'a+b*exp(-(t-c)^2/2/w^2)' 'a=9.9:0.01,b=0.25:0.01,c=4.9:0.01,w=0.6:0.01' mcmc Naccept 20000
(posterior stddevs must match Fisher uncertainties within ~15%, not +30%)
EOF

$VARTOOLS -i $synlc -ascii -oneline -randseed 1 \
    -nonlinfit 'a+b*exp(-(t-c)^2/2/w^2)' 'a=9.9:0.01,b=0.25:0.01,c=4.9:0.01,w=0.6:0.01' \
    mcmc Naccept 20000 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
# Exact Fisher uncertainty for a=10, b=0.3, c=5.0, w=0.5 on 300 uniform pts in [0,10], sig=0.01:
# sigma_b ~ 0.00242, sigma_c ~ 0.00457, sigma_w ~ 0.00484
sb=$(awk -F'=' '/Nonlinfit_b_STDDEV_0/{print $2+0; exit}' $testout)
sc=$(awk -F'=' '/Nonlinfit_c_STDDEV_0/{print $2+0; exit}' $testout)
sw=$(awk -F'=' '/Nonlinfit_w_STDDEV_0/{print $2+0; exit}' $testout)
mcok=$(awk -v sb="$sb" -v sc="$sc" -v sw="$sw" 'BEGIN{
    print (sb > 0.0020 && sb < 0.0028 && sc > 0.0039 && sc < 0.0052 && sw > 0.0041 && sw < 0.0055)?1:0 }')
if (( $mcok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-nonlinfit mcmc stddevs out of expected range: sb=${sb} (~0.0024), sc=${sc} (~0.0046), sw=${sw} (~0.0048)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -nonlinfit covariance ln det(C): p[] holds the diagonal of the Cholesky
# factor L, so ln det(C) = 2 * sum(log(p[i])). For a flat LC with C = diag(0.01)
# (60 points, s=0.1, am=0), chi2 + ln det(C) = 60 * ln(0.01) = -276.3102.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit covariance ln det(C) factor of 2" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{ for(i=0;i<60;i++) printf "%.6f 10.0 0.1\n", 10.0*i/60.0 }' > $synlc

cat > $testc <<EOF
./vartools -i <60-pt flat LC, sig=0.1> -ascii -oneline
    -nonlinfit 'a' 'a=10.0:0.0001' covariance exp am=1e-12 rh=1.0 amoeba maxsteps 100
(Nonlinfit_BestFit_Chi2_0 must be 60*ln(0.01) = -276.3102, not half = -138.1551)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -nonlinfit 'a' 'a=10.0:0.0001' covariance exp am=1e-12 rh=1.0 amoeba maxsteps 100 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
c2=$(awk -F'=' '/Nonlinfit_BestFit_Chi2_0/{print $2+0; exit}' $testout)
c2ok=$(awk -v c="$c2" 'BEGIN{ expv=60.0*log(0.01); d=c-expv; if(d<0)d=-d; print (d < 0.01)?1:0 }')
if (( $c2ok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-nonlinfit covariance chi2+lndet = ${c2} (expected -276.3102)
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -nonlinfit covariance matern: constterm already contains Cov_amp; for nu=0.5
# the Matern kernel must match the exponential kernel identically.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit covariance matern nu=0.5 matches exp kernel" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  s=3;
  for(i=0;i<60;i++){
    t=10.0*i/60.0;
    s=(16807*s)%2147483647; g1=s/2147483647.0;
    s=(16807*s)%2147483647; g2=s/2147483647.0;
    m=10.0+0.3*(g1+g2-1.0)*1.732;
    printf "%.6f %.6f 0.1\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
Compare -nonlinfit covariance exp am=0.25 rh=1.3 vs matern am=0.25 rh=1.3 nu=0.5
(Nonlinfit_BestFit_Chi2_0 must agree to < 1e-4)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -nonlinfit 'a' 'a=10.0:1e-7' covariance exp am=0.25 rh=1.3 amoeba maxsteps 100 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
cexp=$(awk -F'=' '/Nonlinfit_BestFit_Chi2_0/{print $2+0; exit}' $testout)

$VARTOOLS -i $synlc -ascii -oneline \
    -nonlinfit 'a' 'a=10.0:1e-7' covariance matern am=0.25 rh=1.3 nu=0.5 amoeba maxsteps 100 > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
cmat=$(awk -F'=' '/Nonlinfit_BestFit_Chi2_0/{print $2+0; exit}' $testout)

matok=$(awk -v a="$cexp" -v b="$cmat" 'BEGIN{ d=a-b; if(d<0)d=-d; print (d < 1e-4)?1:0 }')
if (( $matok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-nonlinfit matern(nu=0.5) != exp: exp=${cexp}, matern=${cmat}
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc


# -nonlinfit amoeba post-fit variable state: uncertainty estimation must run
# before the final optimum evaluation so parameter variables, linfit parameters,
# and modelvar are left at the best-fit values rather than the last +1 sigma step.
testnumber=$((testnumber+1))
echo "$testnumber. Testing -nonlinfit amoeba leaves parameter variables at best fit" > /dev/stderr

synlc=$(mktemp)
awk 'BEGIN{
  s=3;
  for(i=0;i<300;i++){
    t=10.0*i/300.0;
    s=(16807*s)%2147483647; g1=s/2147483647.0;
    s=(16807*s)%2147483647; g2=s/2147483647.0;
    m=10.0+0.3*exp(-(t-5.0)^2/(2.0*0.5*0.5))+0.01*(g1+g2-1.0)*1.732;
    printf "%.6f %.6f 0.01\n", t, m;
  }
}' > $synlc

cat > $testc <<EOF
./vartools -i <300-pt Gaussian LC> -ascii -oneline
    -nonlinfit 'a+b*exp(-(t-c)^2/2/w^2)' 'a=9.9:0.1,b=0.25:0.1,c=4.9:0.1,w=0.6:0.1' amoeba
    -expr scalar q2=w outputcolumn
(q2 must equal Nonlinfit_w_BestFit_0, not best + 1 sigma)
EOF

$VARTOOLS -i $synlc -ascii -oneline \
    -nonlinfit 'a+b*exp(-(t-c)^2/2/w^2)' 'a=9.9:0.1,b=0.25:0.1,c=4.9:0.1,w=0.6:0.1' amoeba \
    -expr scalar q2=w outputcolumn > $testout 2>/dev/null
lastcode=$?
if (( $lastcode != 0 )) ; then
    rm -f $synlc
    ReportVartoolsError $testnumber $testc $testout $goodout $lastcode
fi
wbest=$(awk -F'=' '/Nonlinfit_w_BestFit_0/{print $2+0; exit}' $testout)
q2=$(awk -F'=' '/q2/{print $2+0; exit}' $testout)
stateok=$(awk -v a="$wbest" -v b="$q2" 'BEGIN{ d=a-b; if(d<0)d=-d; print (d < 1e-10)?1:0 }')
if (( $stateok != 1 )) ; then
    cat > /dev/stderr <<EOF
Unit test produced unexpected output for test number $testnumber
-nonlinfit amoeba left variable perturbed: Nonlinfit_w_BestFit_0=${wbest}, post-fit w=${q2}
EOF
    rm -f $synlc
    exit 1
fi
rm -f $synlc

rm -f $testc $testout $goodout
