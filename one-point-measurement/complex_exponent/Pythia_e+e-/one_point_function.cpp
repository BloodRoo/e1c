//---------------------------------------------------------------------------------------------------------------------
// This code is to study the charged EEC for e+e->4 jets.  
// At parton level: final states: u,u~,d,d~,c,c~,s,s~,b,b~,g
// Final state radiation is on.
// input parameters: totalenergy, numberofevents, randomseed, numofparallel, 1/2(1 for hadronization off, 2 for hadronization on)
//---------------------------------------------------------------------------------------------------------------------
// Header file to access Pythia 8 program elements.
#include "Pythia8/Pythia.h"
#include <iostream>
// #include <omp.h>
#include <fstream>
#include <vector>
#include <complex>
using namespace Pythia8;

// size of the complex grids
constexpr int SIZE = 200;  // Grid size
constexpr double X_MIN = -1.0, X_MAX = 2.0;
constexpr double Y_MIN = 0.0, Y_MAX = 4.0;
using Complex = std::complex<double>;

// Function to initialize the exponent matrix
std::vector<Complex> initialize_exponent_matrix() {
  std::vector<Complex> matrix(SIZE * SIZE);

  double dx = (X_MAX - X_MIN) / SIZE;
  double dy = (Y_MAX - Y_MIN) / SIZE;

  for (int i = 0; i < SIZE; ++i) {
      for (int j = 0; j < SIZE; ++j) {
          double x = X_MIN + (j + 0.5) * dx;  // Center of the grid cell in x
          double y = Y_MIN + (i + 0.5) * dy;  // Center of the grid cell in y
          matrix[i * SIZE + j] = Complex(x, y);
      }
  }
  return matrix;
}
// Function to compute A^z for each element and accumulate results
void apply_exponentiation_and_accumulate(std::vector<Complex>& acc_matrix, 
  const std::vector<Complex>& exponent_matrix, 
  double A) {
for (size_t i = 0; i < acc_matrix.size(); ++i) {
acc_matrix[i] += std::pow(A, exponent_matrix[i]);  // Accumulate A^z
}
}

void export_matrix_to_file(const std::vector<std::complex<double>>& matrix, 
  const std::string& filename) {
std::ofstream file(filename);
if (!file) {
std::cerr << "Error: Unable to open file " << filename << std::endl;
return;
}

for (size_t i = 0; i < SIZE; ++i) {
for (size_t j = 0; j < SIZE; ++j) {
std::complex<double> z = matrix[i * SIZE + j];
file << z.real() << " " << z.imag() << "\t";  // Space-separated real and imaginary parts
}
file << "\n";  // New line after each row
}
file.close();
}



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
  // pythia.readString("111:mayDecay = off");
  // pythia.readString("HadronLevel:Decay = off");
  // pythia.readString("TimeShower:QEDshowerByQ = off");
  // pythia.readString("TimeShower:QEDshowerByL = off");
  // pythia.readString("TimeShower:QEDshowerByOther = off");
  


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
  pythia.readString("WeakSingleBoson:ffbar2gmZ = on");
    //pythia.readString("WeakSingleBoson:all = on");
  //turn off leptonic production, and allow only decays to 5 light quarks
  //-------------------------------------
  pythia.readString("23:onMode = off");
  pythia.readString("23:onIfAny = 1 2 3 4 5");
  pythia.readString("22:onMode = off");
  pythia.readString("22:onIfAny = 1 2 3 4 5");
  



  // initialize the exponent matrix and the result matrix
  std::vector<Complex> exponent_matrix = initialize_exponent_matrix();
  std::vector<Complex> result_matrix(SIZE * SIZE, {0.0, 0.0});




  // Initialization
  pythia.init();

  string numberofevents = string(argv[2]);
  int nEvent = atoi(numberofevents.c_str());

  // Event loops
  for (int iEvent =0; iEvent < nEvent; ++iEvent){
  	pythia.next();

    // particle loop for a single event
    for (int i = 0; i < pythia.event.size(); ++i){
      double ni[4];

      if(pythia.event[i].isFinal()){
        ni[0] = pythia.event[i].e();
        double energyfraction = ni[0]/Q;
        apply_exponentiation_and_accumulate(result_matrix, exponent_matrix, energyfraction);
      }
    }


  }

  string path;
  string numofparallel = string(argv[4]);
  if (optionflag == 1 ){
    path = "data_eec/"+ Etot + "GeV_quark_parton_" + numberofevents + "events_" + numofparallel + "_lin.dat";
  }
  else if (optionflag == 2){
    path = "data_eec/"+ Etot + "GeV_quark_hadron_" + numberofevents + "events_" + numofparallel + "_lin.dat";
  }
  export_matrix_to_file(result_matrix, path);
  export_matrix_to_file(exponent_matrix, "exponent_list.dat");






  if (optionflag == 1){
  	cout << "---------------------------- Finish: hadronization off ---------------------------- " << endl;
  }
  else if (optionflag == 2){
  	cout << "---------------------------- Finish: hadronization on ---------------------------- " << endl;
  }
  cout << " total = " << nEvent << endl;
  //"data tot energy = " << totenergy <<
}
