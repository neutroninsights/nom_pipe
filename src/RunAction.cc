//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file B4/B4a/src/RunAction.cc
/// \brief Implementation of the B4::RunAction class

#include "RunAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"


namespace B4
{

    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    RunAction::RunAction()
    {
        // set printing event number per each event
        G4RunManager::GetRunManager()->SetPrintProgress(1);

        // Create analysis manager
        // The choice of the output format is done via the specified
        // file extension.
        auto analysisManager = G4AnalysisManager::Instance();


        // Create directories
        analysisManager->SetVerboseLevel(1);
        analysisManager->SetNtupleMerging(true);

        // Creating histograms
        // Histograma 2D de las posiciones (x,y) de las particulas que alcanzan el detector
        analysisManager->CreateH2("gammaH2", "Gamma spatial distribution in detector", 80, -5., 5., 80, -5., 5.);
        analysisManager->CreateH2("neutronH2", "Neutron spatial distribution in detector", 80, -5., 5., 80, -5., 5.);

        // Histograma del espectro energetico de gammas y neutrones en el detector
        analysisManager->CreateH1("gKE_det1", "Gamma energy spectrum in detector 1", 10000, 0., 10 * MeV);
        analysisManager->CreateH1("nKE_det1", "Neutron spectrum in detector 1", 100, pow(10, -8) * MeV, 10 * MeV, "MeV", "none", "log");

        analysisManager->CreateH1("gKE_det2", "Gamma energy spectrum in detector 2", 10000, 0., 10 * MeV);
        analysisManager->CreateH1("nKE_det2", "Neutron spectrum in detector 2", 100, pow(10, -8) * MeV, 10 * MeV, "MeV", "none", "log");

        analysisManager->CreateH1("gKE_det3", "Gamma energy spectrum in detector 3", 10000, 0., 10 * MeV);
        analysisManager->CreateH1("nKE_det3", "Neutron spectrum in detector 3", 100, pow(10, -8) * MeV, 10 * MeV, "MeV", "none", "log");

        analysisManager->CreateH1("gKE_det4", "Gamma energy spectrum in detector 4", 10000, 0., 10 * MeV);
        analysisManager->CreateH1("nKE_det4", "Neutron spectrum in detector 4", 100, pow(10, -8) * MeV, 10 * MeV, "MeV", "none", "log");

        analysisManager->CreateH1("ionAtomicMass", "Atomic mass of fission fragments", 200, 0., 200);
		analysisManager->CreateH1("gKE_199Hg", "Gamma energy spectrum from 199Hg nCapture", 10000, 0., 10 * MeV);
        analysisManager->CreateH1("nKE_sed", "Neutron spectrum in sediment layer", 100, pow(10, -8) * MeV, 10 * MeV, "MeV", "none", "log");

 
    }

    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    void RunAction::BeginOfRunAction(const G4Run* /*run*/)
    {
        //inform the runManager to save random number seed
        //G4RunManager::GetRunManager()->SetRandomNumberStore(true);

        // Get analysis manager
        auto analysisManager = G4AnalysisManager::Instance();

        // Open an output file
        //
        G4String fileName = "B4.root";
        // Other supported output types:
        // G4String fileName = "B4.csv";
        // G4String fileName = "B4.hdf5";
        // G4String fileName = "B4.xml";
        analysisManager->OpenFile(fileName);
        G4cout << "Using " << analysisManager->GetType() << G4endl;
    }

    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    void RunAction::EndOfRunAction(const G4Run* /*run*/)
    {
        // print histogram statistics
        //
        auto analysisManager = G4AnalysisManager::Instance();
        if (analysisManager->GetH1(1)) { //aqui he añadido analysisManager->GetH2(1) no se si esta bien
            G4cout << G4endl << " ----> print histograms statistic ";
            if (isMaster) {
                G4cout << "for the entire run " << G4endl << G4endl;
            }
            else {
                G4cout << "for the local thread " << G4endl << G4endl;
            }

            G4cout << " Eg_Detector : mean = "
                << G4BestUnit(analysisManager->GetH1(0)->mean(), "Energy")
                << " rms = "
                << G4BestUnit(analysisManager->GetH1(0)->rms(), "Energy") << G4endl;

            G4cout << " En_Detector : mean = "
                << G4BestUnit(analysisManager->GetH1(1)->mean(), "Energy")
                << " rms = "
                << G4BestUnit(analysisManager->GetH1(1)->rms(), "Energy") << G4endl;

            /* // Intento de aplicar lethargy units al histograma
            G4double lethargy, binEnergy, binData;
            G4double refEnergy = 10 * MeV;
            for (int i = 0; i <= analysisManager->GetH1(5)->get_bins(); i++) {
                
                binEnergy = analysisManager->GetH1(5)->bin_center(i);
                lethargy = std::log(refEnergy / binEnergy);

                binData = analysisManager->GetH1(5)->get_bin_content(i,1);
                analysisManager->GetH1(6)->set_bin_content(i,1,binData / lethargy);
            }
            */

            // save histograms & ntuple
            //
            analysisManager->Write();
            analysisManager->CloseFile();
        }

        //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    }
}
