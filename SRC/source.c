/*********************************************************************************************/
/*  VITESS module source                                                                     */
/*                                                                                           */
/* This module generates trajectories using the flux distribution of a neutron source        */
/* (it normalises intensity according to number of traj., wavelength and angular range, ...) */
/*                                                                                           */
/* The free non-commercial use of these routines is granted providing due credit is given to */
/* the authors.                                                                              */
/*                                                                                           */
/*       Jan  2001  K. Lieutenant  include of ESS parameters, absolute current values        */
/*       Feb  2001  S. Manoshin    include of gravity effect                                 */
/* 1.01  June 2001  K. Lieutenant  avoiding p=0 for angular range, wavelength band,...=0,    */
/*                                 4 pi -> 2 pi for CWS, SOFTABORT                           */
/* 1.02  Nov  2001  K. Lieutenant  correction: SolidAngle(divergence), Time dist. fct.       */
/*                                 data SNS, ILL, HMI  and  ESS_C instead of ESS + Temp.     */
/*                                 all time values in source.c in ms                         */
/*                                 scaling factor -> total flux for SPSS, LPSS               */
/* 1.03  Jan  2002  K. Lieutenant  reorganisation                                            */
/* 1.04  Jun  2002  K. Lieutenant  Writing trace files; 'TotalID' and color introduced;      */
/*                                 Correction: Source ESS_C, ESS_T; dual-spectral moderator; */
/*                                 double for number of trajectories; better error messages  */
/* 1.05  Jul  2002  K. Lieutenant  dual-spectral moderator; declination of moderator         */
/*                                 length of ESS-LP from input, not fixed to 2 ms any more   */
/* 1.06  Apr  2003  K. Lieutenant  determination of flight direction by position at window   */
/*                                 source consisting of 1 to 3 moderators with separate data */
/*                                 F(lambda,t), new mode of tracing                          */
/* 1.07  Jun  2003  K. Lieutenant  some little corrections                                   */
/* 1.08  Nov  2003  K. Lieutenant  changes for 'instrument.dat'; macro pTabF -> fct. IndLT() */
/* 1.09  Feb  2004  K. Lieutenant  Full...Name(); output completed; time range & source data */
/*                                 back to main window; SourceData -> InstrData & SimData    */
/* 1.10  Mar  2004  K. Lieutenant  Correction: normalisation of flux distr. read from file   */
/* 1.11  Jun  2004  K. Lieutenant  Correction: transformation v <-> phi,theta;               */
/*                                 normalisation of traj. for 'direction by window'          */
/*                                 new way of integration in 'LoadWavelengthDistribution'    */
/* 1.11a Nov  2004  K. Lieutenant  'WriteSimData' extended, 'PolDegree'+'FracPolDir' introdu.*/
/* 1.11b Dec  2004  K. Lieutenant  solid angle calculation to general.c, (count rate errors) */
/* 1.12  Aug  2005  D. Champion    special code to describe ISIS source                      */
/* 1.13  Jul  2006  K. Lieutenant  virtual window                                            */
/* 1.14  Apr  2007  D. Champion    fix parameter directory bug in isis moderator file reading*/
/* 1.14a Feb  2010  A. Houben      Bug fix in GetTraceState: index out of array dimension    */
/* 1.15  Mar  2011  K. Lieutenant  ESS and SNS moderator character. as a function of power   */
/* 1.16  Jan  2012  K. Lieutenant  visualization                                             */
/* 1.17  Aug  2012  K. Lieutenant  new characteristics for the ESS cold moderator            */
/* 1.18  Sep  2012  K. Lieutenant  CSNS source                                               */
/* 1.19  Mar  2013  K. Lieutenant  correction ISIS source brlliance                          */
/* 1.20  May  2013  K. Lieutenant  data base versions for moderator characteristics          */
/* 1.21  Sep  2013  K. Lieutenant  time focusing                                             */
/* 1.22  Nov  2013  K. Lieutenant  pancake moderator                                         */
/* 1.23  Mar  2015  K. Lieutenant  correction of solid angle for large declination angles    */
/* 1.24  May  2015  Lieutenant/Zendler  new ESS moderator data (Butterfly)                   */
/* 1.25  Dec  2017  K. Lieutenant  new ESS Butterfly moderator, performance factor           */
/* 1.26  Jan  2020  K. Lieutenant  tidy up, correction reading ISIS moderator data from file */
/* 1.27  Sep  2020  K. Lieutenant  undermoderated neutrons for all moderators, par. renamed  */
/* 1.28  Dez  2020  K. Lieutenant  bunches included                                          */
/* 1.29  Jan  2021  K. Lieutenant  moderator data readable from input string                 */
/* 1.30  Feb  2021  K. Lieutenant  trace functions from 'trace.c'                            */
/* 1.31  Feb  2021  K. Lieutenant  checks of moderator input data                            */
/* 1.32  Jan  2026  K. Lieutenant  prop. window shift, proton energy, Butterfly-1 size       */
/* 1.33a Feb  2026  K. Lieutenant  surface of ESS Butterfly-1 normal to the beam direction   */
/*********************************************************************************************/

#include <ctype.h>
#include <string.h>

#include "init.h"
#include "softabort.h"
#include "intersection.h"
#include "src_modchar.h"
#include "source_csns.h"
#include "source_ess.h"
#include "message.h"
#include "trace.h"
#include "convert.h"


/******************************/
/** Prototypes               **/
/******************************/
short ModInit(int argc, char **argv);                                                  // Reads input parameters and sets global variables of the moderator data
void  SrcInit(int argc, char **argv);                                                  // Reads input parameters and sets global variables of the source and simulation data
void  OwnCleanup();                                                                    // Does module specific cleanup
short ReadModData(char* sFileName);                                                    // Reads moderator parameters from file
void  CompleteModData();                                                               // Fills moderator data structure
void  SetGeometry(char* sColor);                                                       // Fills the structure stGeometry for visualization
void  LoadWavelengthDistribution(Moderator* pMod, TrajParam* pTraj, FctTable* pFluxL); // loads wavelength distribution from file or sets wavelength distribution function
void  LoadTimeDistribution      (Moderator* pMod, TrajParam* pTraj, FctTable* pFluxT); // loads time distribution for the pulse from file or sets time distribution function
void  LoadWavelengthTimeDistrib (Moderator* pMod, TrajParam* pTraj, FctTable* pFluxL); // loads 2D wavelength-time distribution from file
int   PosBehindMod(const int i, const double Y, const double Z);                       // Checks if position of actual moderator is behind another moderator

// ISIS specific funciton
int      binSearch(int, double*, double);
double** matrix(const int,const int);
double   calcFraction(double, double, double, double);


/******************************/
/** Global Variables         **/
/******************************/
// Input parameters
// -----------------

// source, moderator and beamline parameters
Source    stSrc;                // EP    -S             [-]   enum: type of source: NO_TYPE CWS SPSS LPSS
                                // EPICS -K             [-]   enum: kind of source: SRC_SIMPLE  SRC_CWS  SRC_PULSED  SRC_ISIS  SRC_ESS
                                // EP C  -N             [-]   name of the source
                                // EPI   -R   50       [Hz]   pulse frequency
                                // EP    -p    1.0     [ms]   proton pulse length
                                // EP C  -L    0.1     [MW]   average source power
                                // EP    -E    0.0     [GeV]  proton energy
EssModVsn iDataVsn=NO_VERSION;  // E     -v BUTTERFLY1_2016   version of the data base (MEZEI_2001  ZANINI_2012  SCHOENFELDT_2013  VARHEIGHT_2013  BUTTERFLY2_2015  BUTTERFLY1_2016)
char*     sModFileName=NULL;    // EPICS -a                   name of the file containing moderator parameter
char*     pBeamline=NULL;       // E I   -B             [-]   name of the beamline
double    Declination = 0.0;    // EP C  -i    0.0     [deg]  declination between moderator surface normal and propagation window

// simulation parameters
long      nBunches  =1,         // EPICS -l    10       [-]   number of bunches
          nNeutBnch =0;         // EPICS -n    1.0e6    [-]   number of neutron trajectories (events) per bunch
char*     pSimName=NULL;        // EPICS -I             [-]   name or ID of the simulation given by the user (only for indexing)

TrajParam stTraj  [NUM_MOD];    // EPICS -m -M [1,5]   [Ang]  min. and max. of the wavelength range
                                // EP C  -t -T [0,2]   [ms]   min. and max. of the time frame to start neutrons
                                // EP C  -b -c         [deg]  min. horizontal and vertical divergence (absolute value)
                                // EP CS -y -z         [deg]  max. horizontal and vertical divergence (half of angular spread, if min. value is zero)
VtDirect  eDirDet=VT_VIRT_WND;  // EPICS -d VT_VIRT_WND [-]   enum: mode to determine neutron directions: VT_DIVERGENCE  VT_VIRT_WND  VT_REAL_WND

// propagation
double    WindowDist  =  0.0,   // EPICS -D   100.0    [cm]   distance moderator - target window
          WindowWidth =  0.0,   // EPICS -w     3.0    [cm]   width of the propagation window
          WindowHeight=  0.0,   // EPICS -h     3.0    [cm]   height of the propagation window
          WndShiftHor =  0.0,   // EPICS -u     0.0    [cm]   horizontal center position of the propagation window
          WndShiftVert=  0.0;   // EPICS -U     0.0    [cm]   vertical center position of the propagation window

// time window
double    TofWndDist  =  0.0,   // EPIC  -s            [cm]   distance moderator - position of time window (e.g. chopper)
          TofMinWnd   =-1.0e10, // EPIC  -f            [cm]   min and
          TofMaxWnd   = 1.0e10; // EPIC  -F            [cm]   max TOF allowed in time window

// polarisation and special parameters
double    PolVecX     =  1.0,   // EPIC  -X            [cm]   x-component of the polarisation
          PolVecY     =  0.0,   // EPIC  -Y            [cm]   y-component of the polarisation
          PolVecZ     =  0.0,   // EPIC  -V            [cm]   z-component of the polarisation
          PolDegree   =  0.0;   // EPIC  -P            [cm]   degree of polarization [%]

double    TimeMeas   =  0.0,    // EPIC  -A             [s]   time of measurement in second
          LmbdWant   =  0.0;    // EPIC  -W            [Ang]  desired wavelength

extern char* _sTraceFileName;   // EPIC  -r             [-]   name of the file containing the trajectory IDs to be traced
extern VtTrace _eTraceMode;     /* EPIC  -k             [-]   NO_TRACING     : no tracing
                                                              WRITE_TRC_FILES: write trace files for traj. of interest
                                                              ONLY_TRC_TRAJ  : simulation only with traj. of interest  */
// Moderator parameters read from file or from input
// -------------------------------------------------
Moderator stMod   [NUM_MOD];    //   I   -0S  TS1             enum: target station
                                // E     -nt COUPLED [-]      enum: moderator type (POISONED,  DECOUPLED, COUPLED, MULT_SPEC)
                                //  P CS -ns   'C'  [cm]      shape of the moderator (VT_MOD_SQUARE, VT_MOD_CIRCLE)
                                //  P CS -nr   2.0  [cm]      diameter of the moderator
                                // EPICS -nw        [cm]      width of the moderator
                                // EPICS -nh        [cm]      height of the moderator
                                // EPIC  -nX  0.0   [cm]      x-component of the center fo the moderator
                                // EPIC  -nY  0.0   [cm]      y-component of the center fo the moderator
                                // EPIC  -nZ  0.0   [cm]      z-component of the center fo the moderator
                                // EP C  -no        [-]       index: order of moderators: higher number is in background
                                // EP C  -nc        [-]       index: colour for the neutrons leaving this moderator
                                // EP C  -nI        [n/s]     mean neutron current leaving the moderator
                                //  P CS -nF 1e13 [n/cm²/s]   total (average) flux on the moderator surface
                                // EP CS -nT  50    [K]       moderator temperature
                                // E     -np   1.0            performance factor considering losses by the technical realization
                                //  P C  -nf   0.0 [n/cm²/s]  total CW-flux of the under-moderated neutrons on the moderator surface
                                //  P C  -nx   0.9  [1/Ang]   factor for the wavelength dependence of under-moderated neutrons
                                //  P C  -nk   2.2   [-]      scaling factor for the flux of under-moderated neutrons
                                //  P    -nA  30.0  [µs]      ascent time constant of the moderated neutrons in the pulse
                                //  P    -nD 150.0  [µs]      decay time constant of the moderated neutrons in the pulse
                                //  P    -na   2.4  [µs]      ascent time constant of the under-moderated neutrons in the pulse
                                //  P    -nd  12.0  [µs]      decay time constant of the under-moderated neutrons in the pulse
                                //  PICS -nW                  wavelength distribution file
                                //  P    -nV                  time distribution file
                                //  PI   -nU                  wavelength-time distribution file

// Variables determined from input parameters or trajectory data
// -------------------------------------------------------------
double    NumberOfNeutrons=0;   //                    [-]   total number of neutron trajectories (events)
double    Ymin=0.0, Zmin=0.0,   //                   [cm]   Minimal (right edge, bottom edge) and
          Ymax=0.0, Zmax=0.0,   //                   [cm]     maximal (left edge, top edge) horizontal and vertical position
          PortAngle=0.0,        // E                 [deg]  beamport orientation (according to ESS definition 0 ... 360 deg)
          DeclCos  =1.0,        //                          cosinus and sinus of the declination of the moderator
          DeclSin  =0.0;        //                          to the instrument direction
double    FracPolDir = 0.0;     //                          fraction of neutrons in polarization direction

Plane     Endpoint,             //                          structure describing (virtual) window position
          TofWnd;               //                          structure describing time window position

FctTable  stFluxT [NUM_MOD],    //                          data of time distr.
          stFluxL [NUM_MOD],    //                          data of wavelength distr.
          stFluxLT[NUM_MOD];    //                          data of wavelength & time distr.

short     nMod=0,               //                          number of moderators in moderator system
          imod=0,               //                          index of current moderators in moderator system
          ColorByLmbd=FALSE;    //                          option: set color depending on wavelength  (only for ESS Butterfly-1)

char      name[99];


/*******************************************************/
/** ISIS code (structure, prototypes, functions       **/
/*******************************************************/
#include "source_isis.c"


/******************************/
/** Main Program             **/
/******************************/
int main(int argc, char *argv[])
{
  unsigned long i=0;          /* index of the all neutron trajectories  */
  char    sDataVsn[18]="";    /* name of the version used for the flux calculation */
  char    ig1='A', ig2='A';   /* part of the ID of the trajectory */
  long    iBnch=0,            /* index of the bunches */
          iNeut=0;            /* index of the neutron trajectories within the bunch */
  double  prob=0.0,           /* weight of the trajectory */
          TimeAtModerator=0.0,/* starting time of the neutron   [s] */
          TimeAtWnd=0.0,      /* time of arrival a time window [ms] */
          SolAngle=0.0,       /* solid angle of the neutron beam at the moderator              */
          Phi=0.0, Theta=0.0, /* angles of div. from x-dir. in x-y- and x-z-plane (MC choice)  */
          WndY, WndZ,         /* position where trajectory passes window
                                 (MC choice for option eDirDet = VT_REAL_WND or VT_VIRT_WND)   */
          Y0      = 0.0,      /* y-position of the starting point of the neutron in the frame of the moderator */
          Path    = 0.0,      /* flight path between moderator and window                      */
          TimeOF  = 0.0,      /* time of flight from moderator to window                       */
          CenterX = 0.0,
          CenterY = 0.0,      /* averaged values                                               */
          CenterZ = 0.0,      /*     at window                                                 */
          AveTOF  = 0.0,
          SumProb = 0.0,      /* sum of probabilities (counts) used to calculate average values*/
          FactWnd = 1.0,      /* for 'direction by window' */
          dev90   = 0.0,      /* deviation of the ESS beamport from 90° orientation            */
          IsisNorm= 1.0;

  Moderator* pMod=NULL;
  VectorType NullPos={0.0,0.0,0.0};
  Neutron    Output,
             TestNeutron;

  // ISIS specific parameter
  double ISISflux=0.0;

  // --------------
  // Initialisation
  // --------------
  _eModule = MCN_SOURCE;

  Init(argc,argv, _eModule);
  PrintModuleName(_eModule, "1.33a");
  SrcInit(argc, argv);

  bVisInstalled = TRUE;
  if (bVisInstr)
    bBlowUp = TRUE;

  /* reads moderator and ray-tracing data */
  nMod = ModInit(argc, argv);
  if (nMod==0)
    nMod = ReadModData(sModFileName);
  switch (nMod)
  {
    case 0: Error ("Moderator data could not be read");
            break;
    case 1: //if (stSrc.nSource==ESS && (iDataVsn == BUTTERFLY2_2015 || iDataVsn == BUTTERFLY1_2016))
            //  Error("2nd set of moderator data missing! (ESS-Butterfly moderator is treated as a combination of thermal and cold moderator)");
            break;
    case 2: if (stSrc.nSource==ESS && (iDataVsn == BUTTERFLY2_2015 || iDataVsn == BUTTERFLY1_2016) && stMod[0].ModTemp < stMod[1].ModTemp)
              Error("ESS-Butterfly moderator requires that moderator 1 is the thermal and moderator 2 is the cold moderator");
            break;
  }
  CompleteModData();

  LoadTraceFile();

  InitNeutron(&TestNeutron);

  // ---------------------------------------------------------
  //  Normalisation of all moderators and writing to log file
  // ---------------------------------------------------------
  /* simulation parameters and source characteristics */
  if (pSimName != NULL)
    fprintf(LogFilePtr, "\n> Simulation %s of ", pSimName);
  else
    fprintf(LogFilePtr, "\n> Simulation of ");
  if (stSrc.eSrcType == CWS)
  {
    fprintf(LogFilePtr, "constant wave source %s <\n\n", stSrc.pSrcName);
  }
  else
  {
    if (stSrc.eSrcType==SPSS)
    {
      fprintf(LogFilePtr, "short pulse spallation source %s <\n", stSrc.pSrcName);
    }
    else
    {
      fprintf(LogFilePtr, "long pulse spallation source %s <\n", stSrc.pSrcName);
      fprintf(LogFilePtr, "pulse length                 : %7.3f ms \n", 1000.0*stSrc.PulseLength);
      fprintf(LogFilePtr, "duty cycle                   : %7.3f %% \n",  100.0*stSrc.DutyCycle);
    }
    fprintf(LogFilePtr,   "pulse frequency              : %7.3f Hz \n",   stSrc.PulseFreq);
    if (stSrc.Power > 0.0)
      fprintf(LogFilePtr, "average power, proton energy : %7.3f MW   %7.3f GeV\n",   stSrc.Power/1.0e6, stSrc.Voltage/1.0e9);
    if (iDataVsn!=NO_VERSION)
    { ModVsn_ID2Txt(sDataVsn, iDataVsn);
      fprintf(LogFilePtr, "data base version            : %s      \n\n", sDataVsn);
    }
  }

  /* for all moderators in the system */
  for (imod=0; imod < nMod; imod++)
  {
    pMod = &(stMod[imod]);

    if (pMod->nColour != NO_COLOR || pMod->nBackground!=0)
      fprintf(LogFilePtr, "colour %d   spatial order %d\n", pMod->nColour, pMod->nBackground);

    /* load wavelength distribution and time distribution of pulse */
    if(strlen(pMod->sLTFileName) > 0)
    {
      if (pMod->eIsisTS > VT_NO_TS)
      {
        // set up ISIS specific parameters and values
        FILE* IFptr;
        IFptr = openFile(pMod->sLTFileName);
        ISISflux=LoadIsisDistrib(IFptr,stTraj->LambdaMin,stTraj->LambdaMax);
        fclose(IFptr);
        fprintf(LogFilePtr,"Isis moderator - target station %d \n", pMod->eIsisTS);

        // normalisation of ISIS data, which are for 60 µA, and division through frequency
        if (pMod->eIsisTS == VT_TS_1)
          IsisNorm = 160.0/60.0/40.0;  // 60 µA -> 160 µA;   40 Hz
        else
          IsisNorm =  40.0/60.0/10.0;  // 60 µA ->  40 µA;   10 Hz
      }
      else
      {
        LoadWavelengthTimeDistrib(&stMod[imod], &stTraj[imod], &stFluxLT[imod]);
      }
    }
    else
    {
       LoadWavelengthDistribution(&stMod[imod], &stTraj[imod], &stFluxL[imod]);
       if (stSrc.eSrcType != CWS)
         LoadTimeDistribution(&stMod[imod], &stTraj[imod], &stFluxT[imod]);
    }

    /* solid angle [sterad], under which the neutrons leave the moderator */
    if ((eDirDet==VT_REAL_WND || eDirDet==VT_VIRT_WND) && pMod->DistModWnd > 0.0)
    { if (pMod->bCircle)
      { SolAngle = AveSolidAngleC(pMod->Diameter, WindowWidth, WindowHeight, pMod->DistModWnd);
        pMod->WndFact = AveWeightC(pMod->CntrY, pMod->CntrZ, pMod->Diameter,
                                                  WindowWidth, WindowHeight, pMod->DistModWnd);
      }
      else
      {
        // calculate ISIS specific Solid Angle correction
        if (pMod->eIsisTS > VT_NO_TS)
        {
          SolAngle=strArea(pMod->Width/100.0, pMod->Height/100.0,
                           pMod->DistModWnd/100.0, WindowWidth/100.0, WindowHeight/100.0);
          pMod->WndFact=1.0;
          //fprintf(stderr,"ISIS solid angle %g \n",SolAngle);
        }
        else
        {
          SolAngle = AveSolidAngleR(pMod->Width, pMod->Height, WindowWidth, WindowHeight, pMod->DistModWnd);
          /* normalisation factor for 'direction by window' */
          pMod->WndFact = AveWeightR(pMod->CntrY, pMod->CntrZ,
                                            pMod->Width, pMod->Height, WindowWidth, WindowHeight, pMod->DistModWnd);
        }
      }
    }
    else
    { double Tmax = TrueSolidAngle(stTraj[imod].MaxDivY, stTraj[imod].MaxDivZ),
             Tmin = TrueSolidAngle(stTraj[imod].MinDivY, stTraj[imod].MinDivZ);
      SolAngle = Tmax - Tmin;
    }

    /* calculate flux and mean current of the neutron beam */
    if (stSrc.eSrcType == CWS)
    {
       if (pMod->TotFluxMod==0.0)
         pMod->TotFluxMod = 2*M_PI * stFluxL[imod].Int;
       pMod->FUAmpMod = pMod->TotFluxMod / (2*M_PI);
       pMod->FUAmpUM  = pMod->TotFluxUM  / (2*M_PI);
    }
    else
    {
      /* case: flux(lambda,t) was given in a file */
      if (strlen(pMod->sLTFileName) > 0)
      {
        if (pMod->eIsisTS > VT_NO_TS)
        {
          // try and give flux in n/s/cm2
          pMod->TotFluxMod = ISISflux*3.744905847e14*1.1879451;
          pMod->FUAmpMod   = pMod->TotFluxMod / (2*M_PI * stSrc.PulseFreq);
          pMod->FUAmpUM    = pMod->TotFluxUM  / (2*M_PI * stSrc.PulseFreq);
        }
        else
        {
          if (pMod->TotFluxMod==0.0)
            pMod->TotFluxMod = 2*M_PI * stFluxLT[imod].Int * stSrc.PulseFreq;
          if (stSrc.PulseFreq != 0.0)
          { pMod->FUAmpMod  = pMod->TotFluxMod / (2*M_PI * stSrc.PulseFreq);
            pMod->FUAmpUM   = pMod->TotFluxUM  / (2*M_PI * stSrc.PulseFreq);
          }
          else
          { pMod->FUAmpMod  = pMod->TotFluxMod / (2*M_PI);
            pMod->FUAmpUM   = pMod->TotFluxUM  / (2*M_PI);
          }
        }
      }
      /* case ESS, SNS */
      else if (stSrc.nSource==ESS || stSrc.nSource==SNS)
      {
       if (stSrc.nSource==ESS && iDataVsn == BUTTERFLY2_2015)
         pMod->FUAmpMod = EssTotFU2015(pMod->Height, pMod->ModTemp, stSrc.Power, stSrc.PulseFreq, stSrc.PulseLength);
       else if (stSrc.nSource==ESS && iDataVsn == BUTTERFLY1_2016)
         pMod->FUAmpMod = EssTotFU2016(pMod->Height, pMod->ModTemp, stSrc.Power, stSrc.PulseFreq, stSrc.PulseLength, stMod[0].PfmcFact, stMod[1].PfmcFact);
       else
         pMod->FUAmpMod = TotalFU(pMod->ModTemp, stSrc.nSource, pMod->eModType, stSrc.Power, stSrc.PulsePeriod, stSrc.PulseLength);

       pMod->TotFluxMod = 2*M_PI * pMod->FUAmpMod * stSrc.PulseFreq ;
       if (pMod->TotFluxMod==0.0) goto my_exit;
      }
      /* case CSNS */
      else if (stSrc.nSource==CSNS)
      { pMod->FUAmpMod   = CsnsTotalFU(pMod->ModTemp, pMod->eModType, stSrc.Power);
        pMod->TotFluxMod = 2*M_PI * pMod->FUAmpMod * stSrc.PulseFreq ;
      }
      else
      { if (pMod->TotFluxMod==0.0)
          pMod->TotFluxMod = 2*M_PI * stFluxL[imod].Int * stFluxT[imod].Int * stSrc.PulseFreq;
        if (stSrc.PulseFreq != 0.0)
        { pMod->FUAmpMod = pMod->TotFluxMod / (2*M_PI * stSrc.PulseFreq);
          pMod->FUAmpUM  = pMod->TotFluxUM  / (2*M_PI * stSrc.PulseFreq);
        }
        else
        { pMod->FUAmpMod = pMod->TotFluxMod / (2*M_PI);
          pMod->FUAmpUM  = pMod->TotFluxUM  / (2*M_PI);
        }
      }

      switch (pMod->eModType)
      { case MULT_SPEC: fprintf(LogFilePtr, "multi-spectral moderator\n"); break;
        case POISONED : fprintf(LogFilePtr, "decoupled poisoned moderator\n"); break;
        case DECOUPLED: fprintf(LogFilePtr, "decoupled unpoisoned moderator\n"); break;
        case COUPLED  : fprintf(LogFilePtr, "coupled moderator\n"); break;
        case NO_MOD_TYPE: fprintf(LogFilePtr, "no moderator type specified\n"); break;
      }
    }

    /* current not given => current calculated from flux */
    if (pMod->Current==0.0)
    {  pMod->Current = (pMod->TotFluxMod + pMod->TotFluxUM) * pMod->Area * SolAngle / (2*M_PI);
    }
    /* current given => flux calculated from current, if possible */
    else if ((pMod->Area * SolAngle) > 0.0)
    { if (pMod->TotFluxUM > 0.0)
      { pMod->TotFluxMod = pMod->Current * (2*M_PI) / (pMod->Area * SolAngle) * pMod->TotFluxMod /(pMod->TotFluxMod + pMod->TotFluxUM);
        pMod->TotFluxUM  = pMod->Current * (2*M_PI) / (pMod->Area * SolAngle) * pMod->TotFluxUM  /(pMod->TotFluxMod + pMod->TotFluxUM);
      }
      else
      { pMod->TotFluxMod = pMod->Current * (2*M_PI) / (pMod->Area * SolAngle);
      }
    }
    else
    {  pMod->TotFluxMod = 0.0;
    }

    /* factor for normalisation (times in seconds) */
    if (stSrc.eSrcType == CWS)
    { pMod->NormTrj = pMod->Area * SolAngle * (stTraj[imod].LambdaMax - stTraj[imod].LambdaMin) / (NumberOfNeutrons/nMod);
      pMod->NormInt = pMod->Current *         (stTraj[imod].LambdaMax - stTraj[imod].LambdaMin) / (NumberOfNeutrons/nMod);
    }
    else
    { pMod->NormTrj = pMod->Area * SolAngle * stSrc.PulseFreq * (stTraj[imod].LambdaMax - stTraj[imod].LambdaMin) * (stTraj[imod].TimeFrmMax - stTraj[imod].TimeFrmMin)/1000.0 / (NumberOfNeutrons/nMod);
      pMod->NormInt = pMod->Current *                           (stTraj[imod].LambdaMax - stTraj[imod].LambdaMin) * (stTraj[imod].TimeFrmMax - stTraj[imod].TimeFrmMin)/1000.0 / (NumberOfNeutrons/nMod);
    }
    if (pMod->NormTrj==0.0)
      pMod->NormTrj = 1.0 / (pMod->FUAmpMod * NumberOfNeutrons/nMod);
    // test = (pMod->FUAmpMod + pMod->FUAmpUM) * pMod->NormTrj;    // check: test = NormInt ?

    /* write data to output file */
    if (strlen(pMod->sLTFileName) > 0)
    {  fprintf(LogFilePtr, "wavelength-time distr. file  : %s \n",                pMod->sLTFileName);
    }
    else
    {        if (strlen(pMod->sTFileName) > 0)
      {  fprintf(LogFilePtr, "time distribution file       : %s \n",             pMod->sTFileName);
      }
      else if (stSrc.eSrcType != CWS && stSrc.nSource==ANYSOURCE)
      {  fprintf(LogFilePtr, "time constants of the pulse  : %7.3f us  , %7.3f us \n",pMod->TauAscMod *1.0e6,
         pMod->TauDecMod*1.0e6);
      }

      if (strlen(pMod->sLFileName) > 0)
        fprintf(LogFilePtr, "wavelength distribution file : %s \n",             pMod->sLFileName);
      else
        fprintf(LogFilePtr, "moderator temperature        :%8.3f K\n",          pMod->ModTemp);
    }
    if (pMod->PfmcFact!=1.0)
      fprintf(LogFilePtr,   "performance factor           : %7.3f \n",                   pMod->PfmcFact);
    if (pMod->TotFluxMod > 0)
       fprintf(LogFilePtr,"total moderated flux in 2*pi :%13.4e n/(cm^2s) \n",         pMod->TotFluxMod);
    if (pMod->TotFluxUM > 0)
       fprintf(LogFilePtr,"total undermod. flux in 2*pi :%13.4e n/(cm^2s) \n",         pMod->TotFluxUM);
    fprintf(LogFilePtr,   "moderator position           :(%7.3f  %7.3f  %7.3f) cm \n", pMod->CntrX, pMod->CntrY, pMod->CntrZ);
    if (pMod->bCircle)
      fprintf(LogFilePtr, "moderator diameter           : %7.3f cm ",                  pMod->Diameter);
    else
      fprintf(LogFilePtr, "eff. moderator size (W x H)  : %7.3f cm  x %7.3f cm ",      pMod->Width, pMod->Height);
    if (pMod->bModified)
      fprintf(LogFilePtr, "set to real size \n");
    else
      fprintf(LogFilePtr, " \n");

    /* if (eDirDet==VT_REAL_WND)
       fprintf(LogFilePtr, "divergence defined by propagation window \n");
    else if (eDirDet==VT_VIRT_WND)
       fprintf(LogFilePtr, "divergence defined by virtual propagation window \n");
    else
       fprintf(LogFilePtr, "angle of opening used        : %7.3f     x %7.3f deg \n", 2*180*stTraj[imod].MaxDivY/M_PI, 2*180*stTraj[imod].MaxDivZ/M_PI);*/
    fprintf(LogFilePtr,    "time averaged neutron current:%13.4e n/s in%9.6f sr  \n", pMod->Current, SolAngle);
    fprintf(LogFilePtr,    "wavelength band used         : %7.3f Ang - %7.3f Ang \n", stTraj[imod].LambdaMin, stTraj[imod].LambdaMax);
    if (stSrc.eSrcType != CWS)
       fprintf(LogFilePtr, "time interval used           : %7.3f ms  - %7.3f ms \n", stTraj[imod].TimeFrmMin, stTraj[imod].TimeFrmMax);
    if (pMod->Current*(stTraj[imod].LambdaMax-stTraj[imod].LambdaMin)==0.0)
       Warning("The calculated absolute neutron flux for the given parameter set is zero,\n"
               "probably because one parameter has a zero range (e.g. delta_lambda = 0, mod_area = 0, ...)\n"
               "the simulation is performed with a flux normalized to a max. value of 1 n/(cm^2s) \n\n");
    fprintf(LogFilePtr, "\n");
  }  // end loop over moderators

  if (!bVisTraj)
    WriteInstrData(NullPos);
  WriteSimData(TimeMeas, LmbdWant, stSrc.PulseFreq, nNeutBnch, nBunches);

  /* Beamline, Propagation, Polarisation */
  if (pBeamline!=NULL)
    fprintf(LogFilePtr, "Beamline %3s   ", pBeamline);
  if (stSrc.nSource==ESS && iDataVsn >= BUTTERFLY2_2015)
  { dev90 = CalcDev90(PortAngle);
    fprintf(LogFilePtr, "  Orientation : %7.3f deg\n", PortAngle);
  }
  else
  { fprintf(LogFilePtr, "\n");
  }
  fprintf(LogFilePtr,   "  Declination                : %7.3f deg\n", Declination);

  if (eDirDet==VT_DIVERGENCE)
  {
    fprintf(LogFilePtr, "direction by divergence      :\n");
    if (stTraj[0].MinDivY==0.0) fprintf(LogFilePtr, "  horizontal                 : %7.3f deg - %7.3f deg\n", -180.0*stTraj[0].MaxDivY/M_PI,  180.0*stTraj[0].MaxDivY/M_PI);
    else                        fprintf(LogFilePtr, "  horizontal : %7.3f - %7.3f and %6.3f - %6.3f deg\n",   -180.0*stTraj[0].MaxDivY/M_PI, -180.0*stTraj[0].MinDivY/M_PI,
                                                                                                               180.0*stTraj[0].MinDivY/M_PI,  180.0*stTraj[0].MaxDivY/M_PI);
    if (stTraj[0].MinDivZ==0.0) fprintf(LogFilePtr, "  vertical                   : %7.3f deg - %7.3f deg\n", -180.0*stTraj[0].MaxDivZ/M_PI,  180.0*stTraj[0].MaxDivZ/M_PI);
    else                        fprintf(LogFilePtr, "  vertical   : %7.3f - %7.3f and %6.3f - %6.3f deg\n",   -180.0*stTraj[0].MaxDivZ/M_PI, -180.0*stTraj[0].MinDivZ/M_PI,
                                                                                                               180.0*stTraj[0].MinDivZ/M_PI,  180.0*stTraj[0].MaxDivZ/M_PI);
    fprintf(LogFilePtr, "  propagation distance       : %7.3f m\n", WindowDist/100.0);
  }
  else
  { fprintf(LogFilePtr, "%s, distance     : %7.3f m\n", (eDirDet==VT_VIRT_WND ? "virtual window" : "real window   "), WindowDist/100.);
    fprintf(LogFilePtr, "  horizontal range           : %7.3f cm  - %7.3f cm \n", Ymin, Ymax);
    fprintf(LogFilePtr, "  vertical range             : %7.3f cm  - %7.3f cm \n", Zmin, Zmax);
  }

  if (TofMinWnd > -1.0e10 || TofMaxWnd < 1.0e10)
   fprintf(LogFilePtr, "  time window                : %7.3f ms  - %7.3f ms\n", TofMinWnd, TofMaxWnd);

  fprintf(LogFilePtr,  "polarization                 : %7.3f %%  X: %5.3f Y: %5.3f Z: %5.3f\n",
                     PolDegree, PolVecX, PolVecY, PolVecZ);
  if (_sTraceFileName!=NULL)
     fprintf(LogFilePtr, "trace file used              : %s\n", _sTraceFileName);

  /* redefinition in terms of eigenvectors e.g. 0 % means 50% Up and 50% Down */
  FracPolDir  = 0.5 + 0.5*PolDegree/100.0;

  /* General simulation settings */
  if(keygrav == 1)
     fprintf(LogFilePtr,"\nGravity is enabled \n");
  else
     fprintf(LogFilePtr,"\nGravity is disabled \n");
  fprintf(LogFilePtr,"Cutoff probability per traj. : %10.3e \n", wei_min);
  // fprintf(LogFilePtr,"random seed                  : %ld \n",  idum);

  if (NThreads > 0)
    setDetachedWrite();

  DECLARE_ABORT;

  // -------------------------------
  //   Generate neutron trajectories
  // -------------------------------
  for (iBnch=0; iBnch < nBunches; iBnch++)
  {
    for (iNeut=0; iNeut < nNeutBnch; iNeut++)
    {
      CHECK;

      // provide data for progress meter
      if ((i & 0xff) == 0)
      { double No = (double)iBnch * (double)nNeutBnch + (double)iNeut;
        adjustProgress((int)(100.0 * No / NumberOfNeutrons));
      }

      /* ID of the trajectory */
      if (i==4294967295U) // = 2^32-1 = largest unsigned integer number
      {
         i=0;
         if (ig2=='Z')
         {        ig2='A';
            ig1++;
         }
         else
         {  ig2++;
         }
      }
      else
      {  i++;
      }

      InitNeutron(&Output);
      Output.ID.IDGrp[0] = ig1;
      Output.ID.IDGrp[1] = ig2;
      Output.ID.IDNo     = i;
      Output.Debug       = _eTraceMode==WRITE_TRC_FILES ? GetTraceState(Output.ID) : 'N';

      /* choose moderator, if there are more than 1 */
      if (nMod > 1)
        imod = (short) (i % nMod); // i - nMod*(i/nMod);
      else
        imod = 0;
      pMod = &(stMod[imod]);

      Output.Color = pMod->nColour;

      /* MC choice of starting position */
      if (pMod->bCircle)
      {
         double diam, halfdiam;
         diam = pMod->Diameter;
         halfdiam = diam / 2.0;
         do
         {
            Y0                 = pMod->CntrY + halfdiam - diam*Vran();
            Output.Position[2] = pMod->CntrZ + halfdiam - diam*Vran();
         }        /* repeat if starting point is out of circle */
         while (sq(Y0 - pMod->CntrY) + sq(Output.Position[2] - pMod->CntrZ) > sq(halfdiam)) ;
      }
      else
      {
         Y0                = pMod->CntrY + pMod->Width /2.0 - pMod->Width  * Vran();
         Output.Position[2] = pMod->CntrZ + pMod->Height/2.0 - pMod->Height * Vran();
      }

      /* check if another moderator is in front of the actual one */
      if (nMod > 1)
      {
         int im;
         for (im=0; im<nMod; im++)
         { if (im!=imod && PosBehindMod(im, Y0, Output.Position[2]))
           {
             im = -1;
             break;
           }
         }
         if (im < 0) continue;
      }

      /* Declination */
      /* for ESS butterfly 2015: do this after prob is calculated*/
      if(stSrc.nSource!=ESS || iDataVsn != BUTTERFLY2_2015)
      { Output.Position[1] = Y0 * DeclCos - pMod->CntrX * DeclSin;
        Output.Position[0] = Y0 * DeclSin + pMod->CntrX * DeclCos;
      }
      else
      { Output.Position[0] = 0.0;
        Output.Position[1] = Y0;
      }

      /* MC choice of wavelength and starting time */
      if (pMod->eIsisTS > VT_NO_TS)
      {
        ISISgetpoint(&Output.Time, &Output.Wavelength);
      }
      else
      {
        Output.Wavelength = stTraj[imod].LambdaMin  + (stTraj[imod].LambdaMax  - stTraj[imod].LambdaMin)  * Vran();
        Output.Time       = stTraj[imod].TimeFrmMin + (stTraj[imod].TimeFrmMax - stTraj[imod].TimeFrmMin) * Vran();
      }
      if (Output.Wavelength==0.0) continue;

      /* Calculation of intensity expressed by a count rate for this trajectory referring to SPSS, LPSS or CWS */
      if (stSrc.eSrcType == CWS)
      { prob =  pMod->FUAmpMod * pMod->NormTrj * stFluxL[imod].pDisFct(Output.Wavelength, pMod->ModTemp) / stFluxL[imod].Int
              + pMod->FUAmpUM  * pMod->NormTrj * NotMaxwell(Output.Wavelength, pMod->Chi, pMod->Kappa);
      }
      else
      {
         TimeAtModerator = Output.Time * 0.001;  /*  time in seconds  */
         if (stSrc.PulsePeriod > 0.0)
         {
            while(TimeAtModerator < 0.0)               {TimeAtModerator += stSrc.PulsePeriod;}
            while(TimeAtModerator > stSrc.PulsePeriod) {TimeAtModerator -= stSrc.PulsePeriod;}
         }

         if(strlen(pMod->sLTFileName) > 0)
         {
            // case: flux(lambda,t) was given in a file
            if (pMod->eIsisTS > VT_NO_TS)
               prob = IsisNorm * TS.Total * 3.744905847e14 * 1.1879451 * SolAngle * WindowWidth * WindowHeight * stSrc.PulseFreq / NumberOfNeutrons;
            else
               prob = stFluxLT[imod].pDisFct(Output.Wavelength, TimeAtModerator) / stFluxLT[imod].Int * pMod->NormInt;
         }
         else if (stSrc.nSource==ESS || stSrc.nSource==SNS)
         {  // case ESS, SNS
            if (stSrc.nSource==ESS && iDataVsn == BUTTERFLY2_2015)
            {  prob = EssModFU_Butterfly2015(pMod->Height,  stSrc.Power, stSrc.PulseFreq, dev90, &Output, stSrc.PulseLength, stMod[0].PfmcFact, stMod[1].PfmcFact);
               prob = prob / pMod->FUAmpMod * pMod->NormInt;
               Output.Color=GetColour_ESSbutterfly2015(Output.Position[1], dev90);
            }
            else if (stSrc.nSource==ESS && iDataVsn == BUTTERFLY1_2016)
            {  prob = EssModFU_Butterfly2016(pMod->ModTemp, stSrc.Power, stSrc.PulseFreq, dev90, &Output, stSrc.PulseLength, stMod[0].PfmcFact, stMod[1].PfmcFact);
               prob = prob / pMod->FUAmpMod * pMod->NormInt;
               if (ColorByLmbd)
                 Output.Color=GetColour_ESSbutterfly2016(Output.Wavelength);
            }
            else
            {  prob = EssModFU(Output.Wavelength, TimeAtModerator, stSrc.PulseLength) / pMod->FUAmpMod * pMod->NormInt;
            }
         }
         else if (stSrc.nSource==CSNS)
         {  // case CSNS
            prob = CsnsModFU(Output.Wavelength, TimeAtModerator, Output.Position[1], Output.Position[2]) / pMod->FUAmpMod * pMod->NormInt;
         }
         else
         {  prob =  pMod->FUAmpMod * pMod->NormTrj * stFluxL[imod].pDisFct(Output.Wavelength, pMod->ModTemp) / stFluxL[imod].Int * stFluxT[imod].pDisFct(TimeAtModerator, pMod->TauDecMod, pMod->TauDecMod/pMod->TauAscMod, stSrc.PulseLength) / stFluxT[imod].Int
                  + pMod->FUAmpUM  * pMod->NormTrj * NotMaxwell(Output.Wavelength, pMod->Chi, pMod->Kappa)                       * stFluxT[imod].pDisFct(TimeAtModerator, pMod->TauDecUM,  pMod->TauDecUM /pMod->TauAscUM,  stSrc.PulseLength) / stFluxT[imod].Int;
         }
      }

      if(prob <= 0.0) continue;

      /* Declination for ESS butterfly 2015 (others: has been done already)*/
      if(stSrc.nSource==ESS && iDataVsn == BUTTERFLY2_2015)
      { Output.Position[1] = Y0 * DeclCos - pMod->CntrX * DeclSin;
        Output.Position[0] = Y0 * DeclSin + pMod->CntrX * DeclCos;
      }

      /* direction of flight */
      /* defined by starting position on moderator and position on propagation window */
      if (eDirDet!=VT_DIVERGENCE && pMod->DistModWnd > 0.0)
      {
         /* choosing point on propagtion window and calculating distance between points */
         WndY = MonteCarlo(Ymin, Ymax);
         WndZ = MonteCarlo(Zmin, Zmax);
         Path = sqrt( sq(pMod->DistModWnd - Output.Position[0])
                    + sq(WndY - Output.Position[1])
                    + sq(WndZ - Output.Position[2]) );
         /* correction for gravity effect */
         if (keygrav==ON)
            WndZ += 0.5*G*sq(Path/V_FROM_LAMBDA(Output.Wavelength))/10000.;

         Output.Vector[1] = (WndY - Output.Position[1])/Path;
         Output.Vector[2] = (WndZ - Output.Position[2])/Path;
         Output.Vector[0] = sqrt(1.0 - sq(Output.Vector[1]) - sq(Output.Vector[2]));

         /* correcting count rate for an equal distribution in solid angle
            factor: tan'(theta)*tan'(phi) = cos²(theta)*cos²(phi)          */
         Phi   = atan(Output.Vector[1]/Output.Vector[0]);
         Theta = atan(Output.Vector[2]/Output.Vector[0]);

         FactWnd = sq(cos(Theta)*cos(Phi)) / pMod->WndFact;
         prob *= FactWnd;
         prob /= sq(Path/pMod->DistModWnd); //  correction for solid angles in case of different distances from source to (virtual) window
      }
      else
      {
         /* defined by divergence */
         double y=Vran(), z=Vran();
         if (y < 0.5) Phi   =                            stTraj[imod].MaxDivY -  2 * y *(stTraj[imod].MaxDivY - stTraj[imod].MinDivY);
         else         Phi   = 2 * stTraj[imod].MinDivY + stTraj[imod].MaxDivY -  2 * y *(stTraj[imod].MaxDivY - stTraj[imod].MinDivY);
         if (z < 0.5) Theta =                            stTraj[imod].MaxDivZ -  2 * z *(stTraj[imod].MaxDivZ - stTraj[imod].MinDivZ);
         else         Theta = 2 * stTraj[imod].MinDivZ + stTraj[imod].MaxDivZ -  2 * z *(stTraj[imod].MaxDivZ - stTraj[imod].MinDivZ);
         Output.Vector[0] = 1.0 / sqrt(1.0 + sq(tan(Theta)) + sq(tan(Phi)));
         Output.Vector[1] = Output.Vector[0] * tan(Phi);
         Output.Vector[2] = Output.Vector[0] * tan(Theta);
      }

      /* Time fosusing */
      if (TofWndDist > 0.0)
      {  CopyNeutron(&Output, &TestNeutron);
         if (keygrav==ON)
            TimeAtWnd = TestNeutron.Time + NeutronPlaneIntersectionGrav(&TestNeutron,TofWnd);
         else
            TimeAtWnd = TestNeutron.Time + NeutronPlaneIntersection1   (&TestNeutron,TofWnd);
         if (TimeAtWnd < TofMinWnd || TimeAtWnd > TofMaxWnd) continue;
      }

      /* Polarization - spin vectors selected for each trajectory
         from one of the eigenvectors  in the polarisation direction */
      if (Vran() <= FracPolDir)
      {  // spin eigenvector No 1
         Output.Spin[0]= PolVecX;
         Output.Spin[1]= PolVecY;
         Output.Spin[2]= PolVecZ;
      }
      else
      {  // spin eigenvector No 2
         Output.Spin[0]= -PolVecX;
         Output.Spin[1]= -PolVecY;
         Output.Spin[2]= -PolVecZ;
      }

      // Write interaction point
      WriteIAP(&Output, VT_CREATED);

      /* propagation between moderator and window */
      if (keygrav==ON)
         TimeOF = NeutronPlaneIntersectionGrav(&Output,Endpoint);
      else
         TimeOF = NeutronPlaneIntersection1(&Output,Endpoint);

      /* add time of flight (from mod. to window) and calculate average values at window */
      Output.Time += TimeOF;

      CenterX += prob*Output.Position[0];
      CenterY += prob*Output.Position[1];
      CenterZ += prob*Output.Position[2];
      AveTOF  += prob*Output.Time;
      SumProb += prob;
      Output.Probability = prob;

      // Check passing through slit and write interaction point
      if (eDirDet!=VT_VIRT_WND)
      { if (eDirDet==VT_REAL_WND && (  Output.Position[1] < Ymin || Output.Position[1] > Ymax
                                    || Output.Position[2] < Zmin || Output.Position[2] > Zmax ))
        {  WriteIAP(&Output, VT_OUT_OF_WND);
           continue;
        }
        else
        {  WriteIAP(&Output, VT_PASSED);
        }
      }

      // transformation to output co-ordinate system and writing out
      Output.Position[0] = 0.0;
      Output.Position[1]-= WndShiftHor;
      Output.Position[2]-= WndShiftVert;

      if (!bTest && (_eTraceMode!=ONLY_TRC_TRAJ || GetTraceState(Output.ID)=='T'))
         WriteNeutron(&Output);
    }

    // write data set marking the end of the bunch
    if (iBnch < nBunches - 1)
      WriteEOB();

  }  // end loop over trajectories

   // ------------------------------------------------------------
   // Finish: write log, geometry and instrument file, free memory
   // ------------------------------------------------------------
  my_exit:
   if (SumProb != 0.0)
   {
      CenterX /= SumProb;  CenterY /= SumProb;
      CenterZ /= SumProb;  AveTOF  /= SumProb;
      fprintf(LogFilePtr,"Center of beam at window     :(%7.3f  %7.3f  %7.3f) cm \n", CenterX, CenterY, CenterZ);
      fprintf(LogFilePtr,"Average TOF                  : %7.3f ms \n", AveTOF);
   }
   else
   {
      fprintf(LogFilePtr,"\nNo neutrons on the exit of this module \n");
   }

   fprintf(LogFilePtr,"\nnumber of trajectories started         : %11.0f = %ld x %ld\n", NumberOfNeutrons, nBunches, nNeutBnch);

  /* write geometry file */
   SetGeometry("light_blue");

   /* Do module specific cleanups */
   OwnCleanup();

   /* Do the general cleanup */
   Cleanup(-Endpoint.D,WndShiftHor,WndShiftVert, 0.0,0.0);

   return(0);
}


/*******************************************************/
/** Reads input parameters and sets global parameters **/
/*******************************************************/
short ModInit(int argc, char **argv)
{
  int i=0, iM=0, iMax=-1;
  VtModShape cShape=VT_MOD_CIRCLE;
  char*      arg=NULL;

  for (iM=0; iM<NUM_MOD; iM++)
  {
    InitModerator(&stMod[iM]);

    // initialize array pointers
    stFluxL [iM].pTabX=NULL;
    stFluxL [iM].pTabF=NULL;
    stFluxT [iM].pTabX=NULL;
    stFluxT [iM].pTabF=NULL;
    stFluxLT[iM].pTabX=NULL;
    stFluxLT[iM].pTabY=NULL;
    stFluxLT[iM].pTabF=NULL;
  }

  for (i=1; i<argc; i++)
  {
    if (argv[i][0]!='+')
    {
      if (isdigit(argv[i][1]))
      {
        iM = argv[i][1] - 48;
        arg=&argv[i][3];
                           // mod uses as -1aVal: a A     c   d D      f F     h     I     k               o   p       r   s S t T   U   V w W x X   Y   Z
        switch(argv[i][2]) // mod free          :     b B   C     e E      g G   H     j J   K l L m M n N   O   P q Q   R         u   v           y   z
        {
          case 'S':
            stMod[iM].eIsisTS = (VtTS) atoi(arg);     //    [-]    Isis Target station: 1  or  2
            break;
          case 't':
            stMod[iM].eModType= (VtModType) atoi(arg); //    [-]    moderator type
            break;

          case 's':
            cShape = (VtModShape) *arg;                //    [-]    moderator shape
            if (cShape=='C' || cShape=='c')
              stMod[iM].bCircle=TRUE;
            break;
          case 'r':
            stMod[iM].Diameter = (double) atof(arg);   //   [cm]    diameter of the moderator
            break;
          case 'w':
            stMod[iM].Width = (double) atof(arg);      //   [cm]    width of the moderator
            break;
          case 'h':
            stMod[iM].Height = (double) atof(arg);     //   [cm]    height of the moderator
            break;

          case 'X':
            stMod[iM].CntrX = (double) atof(arg);      //   [cm]    diameter of the moderator
            break;
          case 'Y':
            stMod[iM].CntrY = (double) atof(arg);      //   [cm]    width of the moderator
            break;
          case 'Z':
            stMod[iM].CntrZ = (double) atof(arg);      //   [cm]    height of the moderator
            break;

          case 'o':
            stMod[iM].nBackground = (short) atoi(arg); //    [-]    index: order of moderators: higher number is in background
            break;
          case 'c':
            stMod[iM].nColour = (short) atoi(arg);     //    [-]    index: colour for the neutrons leaving this moderator
            break;
          case 'I':
            stMod[iM].Current = (double) atof(arg);    //    [n/s]  Average moderator current (only useful if moderator flux is zero)
            break;

          case 'F':
            stMod[iM].TotFluxMod = (double) atof(arg); // [n/cm²/s] total (average) flux on the moderator surface
            break;
          case 'T':
            stMod[iM].ModTemp = (double) atof(arg);    //     [K]   moderator temperature
            break;
          case 'p':
            stMod[iM].PfmcFact = (double) atof(arg);   //           performance factor considering losses by the technical realization
            break;

          case 'f':
            stMod[iM].TotFluxUM = (double) atof(arg);    // [n/cm²/s] total CW-flux of the under-moderated neutrons on the moderator surface
            break;
          case 'x':
            stMod[iM].Chi = (double) atof(arg);        // [1/Ang]   factor for the wavelength dependence of under-moderated neutrons
            break;
          case 'k':
            stMod[iM].Kappa = (double) atof(arg);      //   [1]     scaling factor for the flux of under-moderated neutrons
            break;

          case 'A':
            stMod[iM].TauAscMod = (double) atof(arg);  //    [µs]   ascent time constant of the moderated neutrons in the pulse
            break;
          case 'D':
            stMod[iM].TauDecMod = (double) atof(arg);  //    [µs]   decay time constant of the moderated neutrons in the pulse
            break;
          case 'a':
            stMod[iM].TauAscUM = (double) atof(arg);   //   [µs]    ascent time constant of the under-moderated neutrons in the pulse
            break;
          case 'd':
            stMod[iM].TauDecUM = (double) atof(arg);   //   [µs]    decay time constant of the under-moderated neutrons in the pulse
            break;

          case 'W':
            strcpy(stMod[iM].sLFileName, arg);         //           wavelength distribution file
            break;
          case 'V':
            strcpy(stMod[iM].sLFileName, arg);         //           time distribution file
            break;
          case 'U':
            strcpy(stMod[iM].sLFileName, arg);         //           wavelength-time distribution file
            break;
        }
        argv[i][0]='+';                               //           this argument is marked as processed
        iMax = maxi(iMax, iM);
      }
    }
  }

  return (iMax+1);
}

void SrcInit(int argc, char **argv)
{
  int    i=0;
  double PolNorm = 0.0;

  char  *arg=NULL;

  // Initialize
  InitSource   (&stSrc);
  InitTrajRange(&stTraj[0]);

  for(i=1; i<argc; i++)
  {
    if(argv[i][0]!='+')
    {
      if (isalpha(argv[i][1]))
      {
        arg=&argv[i][2];
                           // used: a A b B c   d D    E f F     h   i I     k K l L m M n N     p P     r R s S t T     v V w W   X y Y z
        switch(argv[i][1]) // free:           C      e       g G   H     j J                 o O     q Q             u U         x         Z
        {
          /* Simulation */
          case 'l':
            nBunches  = (long) atof(arg);
            break;
          case 'n':
            nNeutBnch = (long) atof(arg);
            break;
          case 'I':
            pSimName  = arg;
            break;

          /* neutron parameters */
          case 'm':
            stTraj[0].LambdaMin = atof(arg); /* [A] */
            break;
          case 'M':
            stTraj[0].LambdaMax = atof(arg);  /* [A] */
            break;
          case 't':
            stTraj[0].TimeFrmMin = atof(arg); /* TimeFrame [TimeFrameMin;TimeFrameMax] at Moderator [ms]*/
            break;
          case 'T':
            stTraj[0].TimeFrmMax = atof(arg);
            break;

          case 'd':
            eDirDet = (VtDirect) atoi(arg);
            if (eDirDet < 0 || eDirDet > 2)
              Error("Wrong parameter for 'direction determination'");
            break;

          case 'b':
            stTraj[0].MinDivY = M_PI*atof(arg)/180.0; /* [deg] */
            break;
          case 'y':
            stTraj[0].MaxDivY = M_PI*atof(arg)/180.0; /* [deg] */
            break;
          case 'c':
            stTraj[0].MinDivZ = M_PI*atof(arg)/180.0;  /* [deg] */
            break;
          case 'z':
            stTraj[0].MaxDivZ = M_PI*atof(arg)/180.0;  /* [deg] */
            break;

          /* source */
          case 'S':
            stSrc.eSrcType = (VtSrcType) atoi(arg); /* 1: CWS; 2: SPSS; 3: LPSS */
            break;
          case 'K':
            stSrc.eSrcKind = (VtSrcKind) atoi(arg); /* SRC_SIMPLE  SRC_CWS  SRC_PULSED  SRC_ISIS  SRC_ESS */
            break;
          case 'N':
            stSrc.pSrcName = arg;
            stSrc.nSource  = SrcName_Txt2ID(arg);
            // SrcNameID2Txt(name, stSrc.nSource);
            break;
          case 'v':
            iDataVsn = (EssModVsn) atoi(arg);       /* version of the data base */
            break;

          case 'R':
            stSrc.PulseFreq = atof(arg);               /* pulse repetition rate  [Hz] */
            if (stSrc.PulseFreq > 0.0)
              stSrc.PulsePeriod = 1.0/stSrc.PulseFreq; /* time between two pulses [s] */
            else
              stSrc.PulsePeriod = 0.0;
            break;
          case 'p':
            stSrc.PulseLength  = atof(arg);             /* LPSS: proton pulselength [ms]  */
            stSrc.PulseLength *= 0.001;                 /* pulse length              [s]  */
            break;
          case 'L':
            stSrc.Power  = atof(arg);                  /* average source power [MW];  */
            stSrc.Power *= 1.0e6;                      /* power                 [W];  */
            break;
          case 'E':
            stSrc.Voltage  = atof(arg);                /* accelerator voltage  [GV] (corresp. to proton energy [GeV]) */
            stSrc.Voltage *= 1.0e9;                    /* voltage               [V];   */
            break;

          case 'a':
            sModFileName=arg;
            break;
          case 'B':
            pBeamline=arg;
            break;
          case 'i':
            Declination = atof(arg);   // angle between moderator surface normal and beamline [deg]
            break;

          /* propagation */
          case 'D':                                                                                   //  distance moderator propagation window [cm]
            WindowDist = (double) atof(arg);
            if (WindowDist < 0.0)
              Error("Distance from moderator to window must have be greater equal zero");
            break;
          case 'w':
            WindowWidth = atof(arg);   // width of propagation window [cm]
            break;
          case 'h':
            WindowHeight = atof(arg);  // height of propagation window [cm]
            break;
          case 'u':
            WndShiftHor  = atof(arg);  // horizontal position of the center of the propagation window [cm]
            break;
          case 'U':
            WndShiftVert = atof(arg);  // vertical position of the center of the propagation window [cm]
            break;

          /* time focusing */
          case 's':                                                                                   //  distance from moderator to position of time window [cm]
            TofWndDist = (double) atof(arg);
            if (TofWndDist < 0.0)
              Error("Distance from moderator to position of time window must have be greater equal zero");
            break;
          case 'f':
            TofMinWnd = atof(arg);     // min. TOF to position to time window [cm]
            break;
          case 'F':
            TofMaxWnd = atof(arg);     // max. TOF to position to time window [cm]
            break;

          /* polarization*/
          case 'X':
            PolVecX = atof(arg);
            break;
          case 'Y':
            PolVecY = atof(arg);
            break;
          case 'V':
            PolVecZ = atof(arg);
            break;
          case 'P':
            PolDegree = atof(arg);
            if(fabs(PolDegree) > 100.)
            Error("polarization degree must be <= 100 ");
            break;

          /* simulation parameters */
          case 'A':
            TimeMeas = (double) atof(arg); /* [s] */
            break;
          case 'W':
            LmbdWant = (double) atof(arg); /* [Ang] */
            break;

          /* special ray-tracing options */
          case 'r':
            _sTraceFileName=arg;
            break;
          case 'k':
            _eTraceMode = (VtTrace) atoi(arg);
            break;

          default:
            fprintf(LogFilePtr,"ERROR: unknown command option: %s\n",argv[i]);
            exit(-1);
            break;
        }
      }
    }
  }

  NumberOfNeutrons = (double)nBunches * (double)nNeutBnch;

  // source type
  if (stSrc.eSrcType==NO_TYPE)
  {
    switch (stSrc.eSrcKind)
    {
      case SRC_SIMPLE:
        stSrc.eSrcType=CWS;
        stSrc.pSrcName="artificial source";
        break;
      case SRC_CWS   :
        stSrc.eSrcType=CWS;
        break;
      case SRC_PULSED:
      case SRC_ESS:
        if (stSrc.PulseLength==0.0) stSrc.eSrcType=SPSS;
        else                        stSrc.eSrcType=LPSS;
        break;
      case SRC_ISIS:
        stSrc.eSrcType=SPSS;
        break;
      default:
        Error("Kind of source not defined");
    }
  }

  // Duty cycle and average proton current
  if (stSrc.PulseLength > 0.0 && stSrc.PulsePeriod > 0.0)
    stSrc.DutyCycle = stSrc.PulseLength / stSrc.PulsePeriod;
  if (stSrc.Power > 0.0 && stSrc.Voltage > 0.0)
    stSrc.CurrAvrg  = stSrc.Power / stSrc.Voltage;

  // Propagation
  if (WindowDist == 0.0 && eDirDet!=VT_DIVERGENCE)
     Error("Direction can only be defined by window, if distance from moderator to window is greater zero ");
  Endpoint.A = 1.0;
  Endpoint.B = 0.0;
  Endpoint.C = 0.0;
  if (eDirDet == VT_VIRT_WND)
    Endpoint.D = 0.0;
  else
    Endpoint.D = -WindowDist;

  Ymin = -0.5*WindowWidth  + WndShiftHor;
  Ymax =  0.5*WindowWidth  + WndShiftHor;
  Zmin = -0.5*WindowHeight + WndShiftVert;
  Zmax =  0.5*WindowHeight + WndShiftVert;

  memcpy(&TofWnd, &Endpoint, sizeof(Endpoint));
  TofWnd.D = -TofWndDist;

  // For the ESS-Butterfly moderators:
  // change old declination angle to real declination and determoine beamport, if applicable
  if (stSrc.nSource==ESS && iDataVsn>=BUTTERFLY2_2015)
  { AnalyzeDecl(Declination);
    CalcPortAngle();
  }

  if (stSrc.nSource==ESS && iDataVsn==BUTTERFLY2_2015)
  { DeclCos = cos(CalcDev90(PortAngle)*M_PI/180.0);
    DeclSin = sin(CalcDev90(PortAngle)*M_PI/180.0);
  }
  else
  { DeclCos = cos(Declination*M_PI/180.0);
    DeclSin = sin(Declination*M_PI/180.0);
  }

  // Polarization, normalise polarization direction
  if (PolVecX==0.0 && PolVecY==0.0 && PolVecZ==0.0)
    PolVecX=1.0;
  PolNorm= sqrt(PolVecX*PolVecX + PolVecY*PolVecY + PolVecZ*PolVecZ);
  PolVecX=PolVecX/PolNorm;
  PolVecY=PolVecY/PolNorm;
  PolVecZ=PolVecZ/PolNorm;

  // ranges for wavelength and time
  if (stTraj[0].LambdaMax <= stTraj[0].LambdaMin)
    Warning("Wavelength range zero or negative");
  if (stSrc.PulseFreq > 0.0 && stTraj[0].TimeFrmMax <= stTraj[0].TimeFrmMin)
    Warning("Time range zero or negative");

  return;
}


/*******************************************************/
/** Does module specific cleanup                      **/
/*******************************************************/
void OwnCleanup()
{
  short m;     /* index for moderators  */

  /* print messages of loops (if existing) */
  // PrintMessage(SRC_L_RANGE_TOO_SMALL, stMod[imod].sLFileName, OFF);
  // PrintMessage(SRC_T_RANGE_TOO_SMALL, stMod[imod].sTFileName, OFF);
  // PrintMessage(SRC_LT_RANGE_TOO_SMALL,stMod[imod].sLTFileName,OFF);


  /* free allocated memory */
  for (m=0; m < nMod; m++)
  {
    if (stFluxL[m].pTabX!=NULL)  free(stFluxL[m].pTabX);
    if (stFluxL[m].pTabF!=NULL)  free(stFluxL[m].pTabF);
    if (stFluxT[m].pTabX!=NULL)  free(stFluxT[m].pTabX);
    if (stFluxT[m].pTabF!=NULL)  free(stFluxT[m].pTabF);
    if (stFluxLT[m].pTabX!=NULL) free(stFluxLT[m].pTabX);
    if (stFluxLT[m].pTabY!=NULL) free(stFluxLT[m].pTabY);
    if (stFluxLT[m].pTabF!=NULL) free(stFluxLT[m].pTabF);
  }
  if (_aTrace!=NULL) free(_aTrace);
}


/********************************************************/
/* reads moderator parameters from file                 */
/********************************************************/
short ReadModData(char* sFileName)
{
  VtModShape eShape=VT_MOD_SQUARE;
  char  sShape[2]="S",
        sBuffer[CHAR_BUF_LENGTH];
  short iM=0, eTS=0;
  FILE* pFileR=NULL;

  pFileR = OpenParameterFile(sFileName, FALSE,"rt");
  if (pFileR==NULL)
    pFileR = OpenPackInpFile(sFileName, FullModPath(stSrc.nSource), FALSE);
  if (pFileR!=NULL)
  {
    /* Read a line for each moderator */
    while (ReadLine(pFileR, sBuffer, sizeof(sBuffer)-1)==TRUE)
    {
      if (stSrc.nSource==ISIS)
      { sscanf(sBuffer, "%lf %hd %s  %lf %lf %lf  %lf %lf  %hd %lf %lf  %s %s %s  %d %lf %lf  %hd  %lf %lf %lf  %lf %lf",
                        &stMod[iM].ModTemp,     &stMod[iM].nColour,     sShape,
                        &stMod[iM].CntrX,       &stMod[iM].CntrY,      &stMod[iM].CntrZ,
                        &stMod[iM].Width,       &stMod[iM].Height,
                        &stMod[iM].nBackground, &stMod[iM].TotFluxMod, &stMod[iM].Current,
                         stMod[iM].sLFileName,   stMod[iM].sTFileName,  stMod[iM].sLTFileName,
                        (int *)&stMod[iM].eModType,    &stMod[iM].TauAscMod , &stMod[iM].TauDecMod,
                        &eTS,
                        &stMod[iM].TotFluxUM,   &stMod[iM].Chi,        &stMod[iM].Kappa,
                        &stMod[iM].TauAscUM,    &stMod[iM].TauDecUM);
      }
      else
      { sscanf(sBuffer, "%lf %hd %s  %lf %lf %lf  %lf %lf  %hd %lf %lf  %s %s %s  %d %lf %lf  %lf  %lf %lf %lf  %lf %lf",
                        &stMod[iM].ModTemp,     &stMod[iM].nColour,     sShape,
                        &stMod[iM].CntrX,       &stMod[iM].CntrY,      &stMod[iM].CntrZ,
                        &stMod[iM].Width,       &stMod[iM].Height,
                        &stMod[iM].nBackground, &stMod[iM].TotFluxMod, &stMod[iM].Current,
                         stMod[iM].sLFileName,   stMod[iM].sTFileName,  stMod[iM].sLTFileName,
                        (int *)&stMod[iM].eModType,    &stMod[iM].TauAscMod , &stMod[iM].TauDecMod,
                        &stMod[iM].PfmcFact,
                        &stMod[iM].TotFluxUM,   &stMod[iM].Chi,        &stMod[iM].Kappa,
                        &stMod[iM].TauAscUM,    &stMod[iM].TauDecUM);
      }

      stMod[iM].eIsisTS = (VtTS) eTS;
      eShape = sShape[0];
      ModShape_ID2Txt(name, eShape);
      if (strcmp(sShape, "C")==0)
      { stMod[iM].Diameter = stMod[iM].Width;
        stMod[iM].Width  = 0.0;
        stMod[iM].Height = 0.0;
        stMod[iM].bCircle = TRUE;
      }
      else
      { stMod[iM].Diameter = 0.0;
        stMod[iM].bCircle  = FALSE;
      }

      iM++;
    }

    fclose(pFileR);
  }

  return iM;
}


/********************************************************/
/* completes moderator data                             */
/********************************************************/
void CompleteModData()
{
  int    iM=0;      // index of moderator
  double dev90=0.0; // deviation of the ESS beamport from 90° orientation

  for (iM=0; iM < nMod; iM++)
  {
    if (iM > 0)
      CopyTrajRange(&stTraj[0], &stTraj[iM]);

    stMod[iM].TauAscMod /= 1.0e06;
    stMod[iM].TauDecMod /= 1.0e06;
    stMod[iM].TauAscUM  /= 1.0e06;
    stMod[iM].TauDecUM  /= 1.0e06;

    if (strcmp(stMod[iM].sLFileName, "none")==0 || strcmp(stMod[iM].sLFileName, "0")==0)
      strcpy(stMod[iM].sLFileName, "");
    if (strcmp(stMod[iM].sTFileName, "none")==0 || strcmp(stMod[iM].sTFileName, "0")==0)
      strcpy(stMod[iM].sTFileName, "");
    if (strcmp(stMod[iM].sLTFileName,"none")==0 || strcmp(stMod[iM].sLTFileName,"0")==0)
      strcpy(stMod[iM].sLTFileName,"");

    if (stMod[iM].bCircle)
      stMod[iM].Area = M_PI * sq(stMod[iM].Diameter) / 4.0;
    else
      stMod[iM].Area = stMod[iM].Height * stMod[iM].Width;

    stMod[iM].DistModWnd = WindowDist-stMod[iM].CntrX;

    if (stSrc.PulseFreq > 0.0)
      stMod[iM].FUAmpUM    = stMod[iM].TotFluxUM / (2.0 * M_PI) / stSrc.PulseFreq;
    else
      stMod[iM].FUAmpUM    = stMod[iM].TotFluxUM / (2.0 * M_PI);
  }

  /* set only moderator option for ESS butterfly: */
  if (stSrc.nSource==ESS && iDataVsn >= BUTTERFLY2_2015)
  {
    dev90 = CalcDev90(PortAngle);

    if (iDataVsn==BUTTERFLY2_2015)
    {
      // set butterfly geometry:
      stMod[0].ModTemp = 325.0;
      stMod[0].CntrX   =   0.0;
      stMod[0].CntrZ   =   0.0;
      stMod[0].nColour   = 1;
      stMod[0].Diameter = 0.0;
      stMod[0].bCircle   = FALSE;
      stMod[0].DistModWnd = WindowDist-stMod[0].CntrX;
      stMod[0].bModified = TRUE;

      stMod[1].ModTemp = 50.0;
      stMod[1].CntrX   = 0.0;
      stMod[1].CntrZ   = 0.0;
      stMod[1].nColour = 2;
      stMod[1].Height   = stMod[0].Height;
      stMod[1].Diameter = 0.0;
      stMod[1].bCircle   = FALSE;
      stMod[1].DistModWnd = WindowDist-stMod[1].CntrX;
      stMod[1].bModified = TRUE;

      stMod[0].PfmcFact = 0.75;
      stMod[1].PfmcFact = 0.75;
      stMod[0].Width = GetModWidth_ESSbutterfly2015(fabs(dev90),stMod[0].ModTemp);
      stMod[1].Width = GetModWidth_ESSbutterfly2015(fabs(dev90),stMod[1].ModTemp);
      stMod[0].CntrY =  0.0;
      stMod[1].CntrY = (dev90>0) ? (stMod[0].Width + stMod[1].Width) / 2.0       : -(stMod[0].Width + stMod[1].Width) / 2.0 ;
      stMod[0].Area  = stMod[0].Height * stMod[0].Width;
      stMod[1].Area  = stMod[1].Height * stMod[1].Width;
      nMod=2;
    }
    else
    { double ModShift = GetShift_ESSbutterfly2016(),
             Width0   = GetModWidth_ESSbutterfly2016(fabs(dev90), stMod[0].ModTemp),
             Width1   = GetModWidth_ESSbutterfly2016(fabs(dev90), stMod[1].ModTemp);

      // use tabulated width if the moderator is used, but width is not given
      if (stMod[0].eModType!=NO_MOD_TYPE && stMod[0].Width==0.0)
      { stMod[0].Width = Width0;
        stMod[0].CntrY = (dev90 > 0.0) ? -stMod[0].Width/2.0 - ModShift :  stMod[0].Width/2.0 + ModShift ;  // thermal
        stMod[0].bModified = TRUE;
      }
      if (stMod[1].eModType!=NO_MOD_TYPE && stMod[1].Width==0.0)
      { stMod[1].Width = Width1;
        stMod[1].CntrY = (dev90 > 0.0) ?  stMod[1].Width/2.0 - ModShift : -stMod[1].Width/2.0 + ModShift ;  // cold
        stMod[1].bModified = TRUE;
      }

      // determine further moderator parameters
      stMod[0].Area  = stMod[0].Height * stMod[0].Width;
      stMod[1].Area  = stMod[1].Height * stMod[1].Width;
      stMod[0].DistModWnd = WindowDist-stMod[0].CntrX;
      stMod[1].DistModWnd = WindowDist-stMod[1].CntrX;

    #ifndef _TEST
      // load flux as a function of hor. position
      LoadHorDistrib(pBeamline);
    #endif
    }

    CopyTrajRange(&stTraj[0], &stTraj[1]);

    // add the second cold moderator for the theta=0 view if the first cold moderator is used:
    if (nMod == 2 && iDataVsn >=BUTTERFLY2_2015 && fabs(dev90) < 0.01)
    {
      nMod = 3;
      stMod[2].nColour    =  2;
      stMod[2].ModTemp    = 50.0;
      stMod[2].CntrX      =  0.0;
      stMod[2].CntrZ      =  0.0;
      if (iDataVsn==BUTTERFLY1_2016)
        stMod[2].CntrY    = stMod[0].CntrY + (stMod[0].Width + stMod[0].Width)/2.0 ; // origin between first 2 moderatotrs (or very close to it)
      else
        stMod[2].CntrY    =-stMod[1].CntrY;                                          // origin in the center of the thermal moderator
      stMod[2].Width      = stMod[1].Width;
      stMod[2].Height     = stMod[1].Height;
      stMod[2].PfmcFact   = stMod[1].PfmcFact;
      stMod[2].nBackground= stMod[1].nBackground;
      stMod[2].Area       = stMod[2].Height * stMod[2].Width;

      stMod[2].bCircle    = FALSE;
      stMod[2].Diameter   = 0.0;
      stMod[2].DistModWnd = WindowDist-stMod[2].CntrX;
      stMod[2].bModified = TRUE;

      CopyTrajRange(&stTraj[0], &stTraj[2]);

      fprintf(LogFilePtr,"3rd moderator was added because of 90 deg position.\n");
    }

    // set automatic color option
    if ((nMod==1 && stMod[0].nColour==0)
     || (nMod==2 && stMod[0].nColour==0 && stMod[1].nColour==0)
     || (nMod==3 && stMod[0].nColour==0 && stMod[1].nColour==0 && stMod[2].nColour==0))
      ColorByLmbd=TRUE;
  }

  return;
}


/*******************************************************/
/** Fills the structure stGeometry for visualization  **/
/*******************************************************/
void SetGeometry(char* sColor)
{
  short m,     /* index for moderators  */
        kc=0,  /* index for circular moderators */
        ks=0;  /* index for rectangular moderators */

  // Geometry data
  if (bVisInstr)
  {
    sprintf(sVisDescrpt, "%s:%s", sModuleName, sColor);
    stGeometry.pDescr  =  sVisDescrpt;
    stGeometry.eModule = _eModule;

    stGeometry.nCircles=0;
    stGeometry.nRectangles=1;

    for (m=0; m < nMod; m++)
    {
      if (stMod[m].bCircle)
        stGeometry.nCircles++;
      else
        stGeometry.nRectangles++;
    }
    if (stGeometry.nCircles > 0)
      stGeometry.pCircle =  (VtCircle*)    calloc(stGeometry.nCircles, sizeof(VtCircle));
    stGeometry.pRectangle = (VtRectangle*) calloc(stGeometry.nRectangles, sizeof(VtRectangle));

    // Moderators
    for (m=0; m < nMod; m++)
    {
      if (stMod[m].bCircle)
      { stGeometry.pCircle[kc].vCntr[0]   = stMod[m].CntrX;
        stGeometry.pCircle[kc].vCntr[1]   = stMod[m].CntrY;
        stGeometry.pCircle[kc].vCntr[2]   = stMod[m].CntrZ;
        stGeometry.pCircle[kc].vNormal[0] = DeclCos;
        stGeometry.pCircle[kc].vNormal[1] = DeclSin;
        stGeometry.pCircle[kc].vNormal[2] = 0.0;
        stGeometry.pCircle[kc].Radius     = BlowUp * stMod[m].Diameter/2.0;
        stGeometry.pCircle[kc].AngleBeg   =   0.0;
        stGeometry.pCircle[kc].AngleEnd   = 359.99;
        kc++;
      }
      else
      { stGeometry.pRectangle[ks].vCntr[0]   = stMod[m].CntrX;
        stGeometry.pRectangle[ks].vCntr[1]   = stMod[m].CntrY;
        stGeometry.pRectangle[ks].vCntr[2]   = stMod[m].CntrZ;
        stGeometry.pRectangle[ks].vNormal[0] = DeclCos;
        stGeometry.pRectangle[ks].vNormal[1] = DeclSin;
        stGeometry.pRectangle[ks].vNormal[2] = 0.0;
        stGeometry.pRectangle[ks].Width      = BlowUp * stMod[m].Width;
        stGeometry.pRectangle[ks].Height     = BlowUp * stMod[m].Height;
        ks++;
      }
    }

    // Propagation window
    stGeometry.pRectangle[ks].vCntr[0]   = WindowDist;
    stGeometry.pRectangle[ks].vCntr[1]   = WndShiftHor;
    stGeometry.pRectangle[ks].vCntr[2]   = WndShiftVert;
    stGeometry.pRectangle[ks].vNormal[0] = 1.0;
    stGeometry.pRectangle[ks].vNormal[1] = 0.0;
    stGeometry.pRectangle[ks].vNormal[2] = 0.0;
    stGeometry.pRectangle[ks].Width      = BlowUp * WindowWidth;
    stGeometry.pRectangle[ks].Height     = BlowUp * WindowHeight;
  }
}


/****************************************************************************************/
/* loads wavelength distribution from file or set 'Maxwellian' as distribution function */
/****************************************************************************************/
void LoadWavelengthDistribution(Moderator* pMod, TrajParam* pTraj, FctTable* pFluxL)
{
  long   i;
  double dDelX=0.0, dF=0.0;
  char   sBuffer[CHAR_BUF_LENGTH]="";
  FILE*  pDisFile=NULL;

  /* loading wavelength distribution file, if its name is given and range is set properly  */
  if(strlen(pMod->sLFileName) > 0)
  {
    if (pTraj->LambdaMin >= 0.0  &&  pTraj->LambdaMax > pTraj->LambdaMin)
    {
      /* opening distribution file */
      pDisFile = OpenParameterFile(pMod->sLFileName, FALSE, "rt");
      if (pDisFile==NULL)
        pDisFile = OpenPackInpFile(pMod->sLFileName, FullModPath(stSrc.nSource), FALSE);
      if (pDisFile!=NULL)
      {
        /* reading number of lines, allocating memory and reading distribution file */
        pFluxL->nLines = LinesInFile(pDisFile);
        pFluxL->pTabX  = (double*) calloc(pFluxL->nLines, sizeof(double));
        pFluxL->pTabF  = (double*) calloc(pFluxL->nLines, sizeof(double));

        for(i=0; i < pFluxL->nLines; i++)
        {
          ReadLine(pDisFile, sBuffer, sizeof(sBuffer)-1);
          sscanf  (sBuffer, "%lf %le", &pFluxL->pTabX[i], &pFluxL->pTabF[i]);
        }

        /* definition of wavelength dist. function after check
           if wavelength range of the simulation is covered by data in file */
        if (pTraj->LambdaMin >= pFluxL->pTabX[0] && pTraj->LambdaMax <= pFluxL->pTabX[pFluxL->nLines-1])
        {
           pFluxL->pDisFct = (double(*)()) UserLambdaDis;
        }
        else
        {  fprintf(LogFilePtr,"ERROR: The wavelength range given in %s is smaller than that in the simulation\n", pMod->sLFileName);
           exit(-1);
        }

        /* integration of function f(lambda) and storing of ln f */
        pFluxL->Int=0.0;
        for(i=1; i < pFluxL->nLines; i++)
        {
          dDelX =  pFluxL->pTabX[i] - pFluxL->pTabX[i-1];
          dF    = (pFluxL->pTabF[i] + pFluxL->pTabF[i-1])/2.0;
          pFluxL->Int += dF*dDelX;
        }
        for(i=0; i < pFluxL->nLines; i++)
        {
          if (pFluxL->pTabF[i] <= 0.0)
            pFluxL->pTabF[i] = -100.0;
          else
            pFluxL->pTabF[i] = log(pFluxL->pTabF[i]);
        }

        /* closes distribution file */
        fclose(pDisFile) ;
      }
      else
      { fprintf(LogFilePtr,"ERROR: Can't open %s to read user given wavelength distribution\nPlease copy (from ...FILES/moderators/...) to input directory\n",
                               pMod->sLFileName);
        exit (-1);
      }
    }
    else
    { fprintf(LogFilePtr,"ERROR: You have to specify the wavelength range properly!\n");
      exit(-1);
    }
  }
  else
  {
   /* otherwise use Maxwellian distribution */
   pFluxL->pDisFct = (double(*)()) Maxwellian;
   pFluxL->Int    = 1.0 ;
  }
}


/**************************************************************************************************************/
/* loads time distribution for the pulse from file or set 'PulseShape' or 'PulseInt' as distribution function */
/**************************************************************************************************************/
void LoadTimeDistribution(Moderator* pMod, TrajParam* pTraj, FctTable* pFluxT)
{
  long   i;
  double X1, X2, dDelX=0.0;
  char   sBuffer[CHAR_BUF_LENGTH]="";
  FILE*  pDisFile=NULL;

  /* loading time distribution file, if its name is given and range is set properly */
  if(strlen(pMod->sTFileName) > 0)
  {
    if (pTraj->TimeFrmMax > pTraj->TimeFrmMin)
    {
      /* opening distribution file */
      pDisFile = OpenParameterFile(pMod->sTFileName, FALSE, "rt");
      if (pDisFile==NULL)
        pDisFile = OpenPackInpFile(pMod->sTFileName, FullModPath(stSrc.nSource), FALSE);
      if (pDisFile!=NULL)
      {
        /* reading number of lines, allocating memory and reading distribution file */
        pFluxT->nLines = LinesInFile(pDisFile);
        pFluxT->pTabX = (double*) calloc(pFluxT->nLines, sizeof(double));
        pFluxT->pTabF = (double*) calloc(pFluxT->nLines, sizeof(double));

        for (i=0; i < pFluxT->nLines; i++)
        {
          ReadLine(pDisFile, sBuffer, sizeof(sBuffer)-1);
          sscanf  (sBuffer, "%lf %le", &pFluxT->pTabX[i], &pFluxT->pTabF[i]);
        }

        /* definition of time distribution function after check
           if time range of the simulation is covered by data in file */
        if (pTraj->TimeFrmMin >= pFluxT->pTabX[0] &&  pTraj->TimeFrmMax <= pFluxT->pTabX[pFluxT->nLines-1])
        {
          pFluxT->pDisFct = (double(*)()) UserTimeDis;
        }
        else
        { fprintf(LogFilePtr,"ERROR: The time range given in %s is smaller than that in the simulation\n", pMod->sTFileName);
          exit(-1);
        }

        /* integration  function f(time) and saves ln(f) */
        pFluxT->Int=0.0;
        for (i=0; i < pFluxT->nLines; i++)
        { /* binning of X_i */
          if (i==0)
          { if (pFluxT->pTabX[i]==0.0)
            { X1 = 0.0;
              X2 = 0.5*pFluxT->pTabX[i+1];
            }
            else
            { X2 = exp((log(pFluxT->pTabX[i]) + log(pFluxT->pTabX[i+1])) / 2.0);
              X1 = sq(pFluxT->pTabX[i]) / X2;
            }
          }
          else if (i == pFluxT->nLines - 1)
          { X1 = exp((log(pFluxT->pTabX[i]) + log(pFluxT->pTabX[i-1])) / 2.0);
            X2 = sq(pFluxT->pTabX[i]) / X1;
          }
          else
          { if (pFluxT->pTabX[i-1]==0.0)
              X1 = 0.5*pFluxT->pTabX[i];
            else
              X1 = exp((log(pFluxT->pTabX[i]) + log(pFluxT->pTabX[i-1])) / 2.0);
            X2 = exp((log(pFluxT->pTabX[i]) + log(pFluxT->pTabX[i+1])) / 2.0);
          }
          dDelX = X2 - X1;

          /* integration, factor 1000. because time values are given in ms instead of s  */
          pFluxT->Int += pFluxT->pTabF[i]*dDelX / 1000.0;

          /* storing of logarithmic values ln(f(lambda,time)) */
          if (pFluxT->pTabF[i] <= 0.0)
            pFluxT->pTabF[i] = -100.0;
          else
            pFluxT->pTabF[i] = log(pFluxT->pTabF[i]);
        }

        /* closing distribution file */
        fclose(pDisFile) ;
      }
      else
      { fprintf(LogFilePtr,"ERROR: Can't open %s to read user given time distribution\nPlease copy (from ...FILES/moderators/...) to input directory\n", pMod->sTFileName);
        exit (-1);
      }
    }
    else
    { fprintf(LogFilePtr,"ERROR: You have to specify the -t and -T option properly!\n");
      exit(-1);
    }
  }
  else
  {
    switch (stSrc.eSrcType)
    {
      case SPSS: pFluxT->pDisFct = (double(*)()) PulseShapeP;    break;
      case LPSS: pFluxT->pDisFct = (double(*)()) LongPulseShape; break;
      default  : fprintf(LogFilePtr,"ERROR: Wrong value %d for variable 'source type'\n", stSrc.eSrcType);
                 exit(-1);
    }
    pFluxT->Int = 1.0 ;
  }
}


/********************************************************/
/* loads 2D wavelength-time distribution from file      */
/********************************************************/
void  LoadWavelengthTimeDistrib(Moderator* pMod, TrajParam* pTraj, FctTable* pFluxLT)
{
  long   i, j;
  double X1, X2, dDelX=0.0, Y1, Y2, dDelY=0.0;
  char   sBuffer[CHAR_BUF_LARGE]="";
  FILE*  pDisFile=NULL;

  /* loading distribution file, if its range is set properly  */
  if (pTraj->TimeFrmMax > pTraj->TimeFrmMin &&
      pTraj->LambdaMax  > pTraj->LambdaMin  && pTraj->LambdaMin >= 0.0)
  {
    /* openíng distribution file */
    pDisFile = OpenParameterFile(pMod->sLTFileName, FALSE, "rt");
    if (pDisFile==NULL)
      pDisFile = OpenPackInpFile(pMod->sLTFileName, FullModPath(stSrc.nSource), FALSE);
    if (pDisFile!=NULL)
    {
      /* reading number of lines, allocating memory and reading distribution file */
      pFluxLT->nLines   = LinesInFile  (pDisFile) - 1;
      pFluxLT->nColumns = ColumnsInFile(pDisFile);
      pFluxLT->pTabX = (double*) calloc(pFluxLT->nLines,   sizeof(double));
      pFluxLT->pTabY = (double*) calloc(pFluxLT->nColumns, sizeof(double));
      pFluxLT->pTabF = (double*) calloc(pFluxLT->nColumns*pFluxLT->nLines, sizeof(double));

      ReadLine  (pDisFile, sBuffer, sizeof(sBuffer)-1);
      StrgScanLF(sBuffer, pFluxLT->pTabY, pFluxLT->nColumns, 0);

      for (i=0; i < pFluxLT->nLines; i++)
      {
        ReadLine  (pDisFile, sBuffer, sizeof(sBuffer)-1);
        sscanf    (sBuffer, "%lf", &pFluxLT->pTabX[i]);
        StrgScanLF(sBuffer, &pFluxLT->pTabF[IndLT(i,0)], pFluxLT->nColumns, 1);
      }

      /* definition of wavelength-time distribution function after check
         if time and wavelength range of the simulation is covered by data in file */
      if (   pTraj->TimeFrmMin >= pFluxLT->pTabX[0]
          && pTraj->TimeFrmMax <= pFluxLT->pTabX[pFluxLT->nLines-1]
          && pTraj->LambdaMin  >= pFluxLT->pTabY[0]
          && pTraj->LambdaMax  <= pFluxLT->pTabY[pFluxLT->nColumns-1])
      {
        pFluxLT->pDisFct = (double(*)()) UserLmbdTimeDis;
      }
      else
      { fprintf(LogFilePtr,"ERROR: The wavelength or the time range given in %s is smaller than that in the simulation\n", pMod->sLTFileName);
        exit(-1);
      }

      /* integrating function f(lambda, time) */
      /* x range devided into logarithmicly increasing bins */
      pFluxLT->Int=0.0;
      for (i=0; i < pFluxLT->nLines; i++)
      { /* binning of X_i */
        if (i==0)
        { if (pFluxLT->pTabX[i]==0.0)
          { X1 = 0.0;
            X2 = 0.5*pFluxLT->pTabX[i+1];
          }
          else
          { X2 = exp((log(pFluxLT->pTabX[i]) + log(pFluxLT->pTabX[i+1])) / 2.0);
            X1 = sq(pFluxLT->pTabX[i]) / X2;
          }
        }
        else if (i == pFluxLT->nLines - 1)
        { X1 = exp((log(pFluxLT->pTabX[i]) + log(pFluxLT->pTabX[i-1])) / 2.0);
          X2 = sq(pFluxLT->pTabX[i]) / X1;
        }
        else
        { if (pFluxLT->pTabX[i-1]==0.0)
            X1 = 0.5*pFluxLT->pTabX[i];
          else
            X1 = exp((log(pFluxLT->pTabX[i]) + log(pFluxLT->pTabX[i-1])) / 2.0);
          X2 = exp((log(pFluxLT->pTabX[i]) + log(pFluxLT->pTabX[i+1])) / 2.0);
        }
        dDelX = X2 - X1;

        for (j=0; j < pFluxLT->nColumns; j++)
        {
          /* binning of Y_j */
          if (j==0)
          { if (pFluxLT->pTabY[j]==0.0)
            { Y1 = 0.0;
              Y2 = 0.5*pFluxLT->pTabY[j+1];
            }
          else
            { Y2 = exp((log(pFluxLT->pTabY[j]) + log(pFluxLT->pTabY[j+1])) / 2.0);
              Y1 = sq(pFluxLT->pTabY[j]) / Y2;
            }
          }
          else if (j == pFluxLT->nColumns - 1)
          { Y1 = exp((log(pFluxLT->pTabY[j]) + log(pFluxLT->pTabY[j-1])) / 2.0);
            Y2 = sq(pFluxLT->pTabY[j]) / Y1;
          }
          else
          { if (pFluxLT->pTabY[j-1]==0.0)
              Y1 = 0.5*pFluxLT->pTabY[j];
            else
              Y1 = exp((log(pFluxLT->pTabY[j]) + log(pFluxLT->pTabY[j-1])) / 2.0);
          Y2 = exp((log(pFluxLT->pTabY[j]) + log(pFluxLT->pTabY[j+1])) / 2.0);
          }
          dDelY = Y2 - Y1;

          /* integration, factor 1000. because time values are given in ms instead of s  */
          pFluxLT->Int += pFluxLT->pTabF[IndLT(i,j)]*dDelX*dDelY / 1000.0;
        } // end for loop over columns (index j)
      }   // end for loop over lines (index i)

      /* ISIS normalisation: FU/proton -> FU */
      if (pFluxLT->Int < 1.0 && pMod->eIsisTS > VT_NO_TS)
      {
        double fact = pMod->eIsisTS == VT_TS_1 ? 1.8e-04 / E_C : 0.6e-04 / E_C;

        for (i=0; i < pFluxLT->nLines; i++)
          for (j=0; j < pFluxLT->nColumns; j++)
            pFluxLT->pTabF[IndLT(i,j)] *= fact;

        pFluxLT->Int *= fact;
      }

      /* storing of logarithmic values ln(f(lambda,time)) to save calculation time during run */
      for (i=0; i < pFluxLT->nLines; i++)
      { for (j=0; j < pFluxLT->nColumns; j++)
        {
          if (pFluxLT->pTabF[IndLT(i,j)] <= 0.0)
            pFluxLT->pTabF[IndLT(i,j)] = -100.0;
          else
            pFluxLT->pTabF[IndLT(i,j)] = log(pFluxLT->pTabF[IndLT(i,j)]);
        }
      }

      /* closes distribution file */
      fclose(pDisFile) ;
    }
    else  // distribution file not existing
    { fprintf(LogFilePtr,"ERROR: Can't open %s to read user given wavelength-time distribution\nPlease copy (from ...FILES/moderators/...) to input directory\n", pMod->sLTFileName);
      exit (-1);
    }
  }
  else // ranges not properly set
  { fprintf(LogFilePtr,"ERROR: You have to specify the parameters -m and -M as well as -t and -T properly!\n");
    exit(-1);
  }
}


/****************************************************************************************/
/* Checks whether position (X,Y) of actual moderator 'imod' is behind moderator i       */
/****************************************************************************************/
int  PosBehindMod(const int i, const double Y, const double Z)
{
  return stMod[i].nBackground < stMod[imod].nBackground &&
    (  ( stMod[i].bCircle &&   sq(Y-stMod[i].CntrY) + sq(Z-stMod[i].CntrZ) <= sq(stMod[i].Diameter/2.0) ) ||
       (!stMod[i].bCircle && fabs(Y-stMod[i].CntrY) <= 0.5*stMod[i].Width
                                && fabs(Z-stMod[i].CntrZ) <= 0.5*stMod[i].Height) );
}



/*******************************************************/
/* ISIS SPECIFIC FUNCTIONS                             */
/*******************************************************/
double** matrix(const int m,const int n)
/*!
  Determine a double matrix
*/
{
  int i;
  double* pv;
  double** pd;

  if (m<1) return 0;
  if (n<1) return 0;
  pv = (double*) malloc(m*n*sizeof(double));
  pd = (double**) malloc(m*sizeof(double*));
  if (!pd)
    {
      fprintf(stderr,"No room for matrix!\n");
      exit(1);
    }
  for (i=0;i<m;i++)
    pd[i]=pv + (i*n);
  return pd;
}


int    binSearch(int Npts,double* AR,double V)
/*!
  Object is to find the point in
  array AR, closest to the value V
  Checked for ordered array returns lower of backeting objects
*/
{
  int klo,khi,k;
  if (Npts<=0)
    return 0;
  if (V>AR[Npts-1])
    return Npts;

  if(AR[0]>0.0)AR[0]=0.0;

  if (V<AR[0])
    {
      // if(AR[0]>0.0)AR[0]=0.0;
      fprintf(stderr,"here");
      return 0;
    }
  klo=0;
  khi= Npts-1;
  while (khi-klo >1)
    {
      k=(khi+klo) >> 1;    // quick division by 2
      if (AR[k]>V)
        khi=k;
      else
        klo=k;
    }
  return khi;
}


double calcFraction(double EI,double EE,double Ea,double Eb)
/*!
  Calculate the fraction of the bin between Ea -> Eb
  that is encompassed by EI->EE
*/
{
  double frac;
  double dRange;

  if (EI>Eb)
    return 0.0;
  if (EE<Ea)
    return 0.0;

  dRange=Eb-Ea;
  frac=(EI>Ea) ? (Eb-EI)/dRange : 1.0;


  frac-=(EE<Eb) ? (Eb-EE)/dRange : 0.0;

  //  if(frac != 1.0)
  //  fprintf(stderr,"frac %g, Ea %g,Eb %g, EI %g, EE %g\n",frac,Ea,Eb,EI,EE);

  return frac;
}
