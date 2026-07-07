//---------------------------------------------------------------------------------------------------------------------
// At parton level: final states: u,u~,d,d~,c,c~,s,s~,b,b~,g
// Final state radiation is on.
// input parameters: totalenergy, numberofevents, randomseed, numofparallel, 1/2(1 for hadronization off, 2 for hadronization on)
//---------------------------------------------------------------------------------------------------------------------
// Header file to access Pythia 8 program elements.
#include "Pythia8/Pythia.h"
#include <iostream>
#include <omp.h>
#include <fstream>
using namespace Pythia8;

int main(int argc, char *argv[]) {
  Pythia pythia;

  string randomseed = string(argv[3]);
  pythia.readString("Random:setSeed = on");
  pythia.readString(("Random:seed = "+randomseed).c_str());


  // Set beam to ee
  //---------------------------------------
  pythia.readString("Beams:idA = 11");
  pythia.readString("Beams:idB = -11");
  // double mZ = pythia.particleData.m0(23);
  string Etot = string(argv[1]);
  double Q = atoi(Etot.c_str());
  pythia.readString(("Beams:eCM = "+Etot).c_str());

  //set alpha_s, and two loop running for the process
  //--------------------------------------
  //note that this is the value at M_Z
  pythia.readString("SigmaProcess:alphaSvalue = 0.118");
  pythia.readString("SigmaProcess:alphaSorder = 2");

  //also set alpha_s, and two loop running and CMW scheme (so that it gets the two loop cusp) for the shower. Here we have only timeshower
  pythia.readString("TimeShower:alphaSvalue = 0.118");
  pythia.readString("TimeShower:alphaSorder = 2");
  pythia.readString("TimeShower:alphaSuseCMW = on");

  //turn off matrix element corrections in the shower
  //pythia.readString("TimeShower:MEcorrections = off");

  //allow no substructure in e+- beams
  //-------------------------------------
  pythia.readString("PDF:lepton = off");

  //if we want to cut off where the hadronization scale starts, the commands in both pythia and Vincia are below. Note that the default is now 0.8. Note also that one can change
  //the cutoff type. This is currently in p_T^2
  //pythia.readString("TimeShower:pTmin=1.2");
  //pythia.readString("Vincia:cutoffScale=0.4");

  //turn off hadronization
  //-------------------------------------
  string partonflag = string(argv[5]);
  double optionflag = atoi(partonflag.c_str());
  if (optionflag == 1){
  	pythia.readString("HadronLevel:all = off");
  	cout << "---------------------------- hadronization off ---------------------------- " << endl;
  }
  else if (optionflag == 2){
  	pythia.readString("HadronLevel:all = on");
  	cout << "---------------------------- hadronization on ---------------------------- " << endl;
  }
  else {
  	cout << "error : set 1 for hadronization off or 2 for hadronization on !" << endl;
  	exit(1);
  }
  

  //turn on process
  //-------------------------------------
  // pythia.readString("WeakSingleBoson:ffbar2gmZ = on");
  pythia.readString("HiggsSM:ffbar2H = on");
  pythia.readString("25:onMode=off");
  pythia.readString("25:onIfMatch = 21 21");
    //pythia.readString("WeakSingleBoson:all = on");
  //turn off leptonic production, and allow only decays to 5 light quarks
  //-------------------------------------
  // pythia.readString("23:onMode = off");
  // pythia.readString("23:onIfAny = 1 2 3 4 5");
  // pythia.readString("22:onMode = off");
  // pythia.readString("22:onIfAny = 1 2 3 4 5");
  
  int numofgrids = 100; 
  Hist ceeclinplot("charged eec: linear plot", numofgrids, 0.0, 2.0);
  // Hist ceeclogplot("charged eec: log plot", 120, -15.0, 0.0);
  // Initialization
  pythia.init();

  // The number of cores
  // omp_set_num_threads(6);

  // Counting the number of equilateral triangles
  //int counting = 0;
  //int counting2 = 0;
  string numberofevents = string(argv[2]);
  int nEvent = atoi(numberofevents.c_str());

  // Event loops
  for (int iEvent =0; iEvent < nEvent; ++iEvent){
  	pythia.next();

    //
    // Jet analysis
    // Jet numbers and the total energy Q.
    //int numofjets = 0;
    //double totenergy = 0;
    //int flag = -1;

    //for (int i = 0; i < pythia.event.size(); ++i){
    //  if (pythia.event[i].isFinal()){
    //      numofjets ++;
    //      totenergy += pythia.event[i].e();
    //  }
    //}

    // Three-vector momentum
    for (int i = 0; i < pythia.event.size(); ++i){
      double ni[4],nj[4];

      if(pythia.event[i].isFinal()){
        ni[0] = pythia.event[i].e();
        double energyfraction = ni[0]/Q;
        for(int j = 0; j < numofgrids; ++j){
          double powvalue = 1.0/numofgrids*(2*j+1);
          ceeclinplot.fill(powvalue, pow(energyfraction,powvalue));
        }
      }
    }


    // Output files
    string path;
    string numofparallel = string(argv[4]);
    if (optionflag == 1 ){
    	path = "data_eec/"+ Etot + "GeV_gluon_parton_" + numberofevents + "events_" + numofparallel + "_lin.dat";
    	//path2 = "data_ceec/"+ Etot + "GeV_quark_parton_" + numberofevents + "events_" + numofparallel + "_log.dat";
    }
    else if (optionflag == 2){
    	path = "data_eec/"+ Etot + "GeV_gluon_hadron_" + numberofevents + "events_" + numofparallel + "_lin.dat";
    	//path2 = "data_ceec/"+ Etot + "GeV_quark_hadron_" + numberofevents + "events_" + numofparallel + "_log.dat";
    }
    ceeclinplot.table(path.c_str());
    //ceeclogplot.table(path2.c_str());

  }
  if (optionflag == 1){
  	cout << "---------------------------- Finish: hadronization off ---------------------------- " << endl;
  }
  else if (optionflag == 2){
  	cout << "---------------------------- Finish: hadronization on ---------------------------- " << endl;
  }
  cout << " total = " << nEvent << endl;
  //"data tot energy = " << totenergy <<
}
