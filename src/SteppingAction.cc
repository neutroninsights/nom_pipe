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
/// \file B4/B4a/src/SteppingAction.cc
/// \brief Implementation of the B4a::SteppingAction class

#include "SteppingAction.hh"
#include "EventAction.hh"
#include "DetectorConstruction.hh"
#include "G4AnalysisManager.hh"

#include "G4Step.hh"
#include "G4RunManager.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "G4IonTable.hh"

using namespace B4;

namespace B4a
{

    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    SteppingAction::SteppingAction(const DetectorConstruction* detConstruction,
        EventAction* eventAction)
        : fDetConstruction(detConstruction),
        fEventAction(eventAction)
    {}

    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

    void SteppingAction::UserSteppingAction(const G4Step* step)
    {
        // Collect energy and track length step by step

        // get volume of the current step. load shield and detector volumes
        auto volume = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
		auto volName = volume->GetName();

        // energy deposit and step length
        auto edep = step->GetTotalEnergyDeposit();
        auto stepLength = step->GetStepLength();
        // Track incidental energy in the detector volume for H1 histograms
        G4double postkinEnergy = step->GetPostStepPoint()->GetKineticEnergy();
        G4double prekinEnergy = step->GetPreStepPoint()->GetKineticEnergy();
        G4double kinEnergy = prekinEnergy - postkinEnergy;

        auto particle = step->GetTrack()->GetDefinition();

        G4int trackID = step->GetTrack()->GetTrackID();

        G4ThreeVector position = step->GetPostStepPoint()->GetPosition();
        G4double x = position.x();
        G4double y = position.y();
        G4double z = position.z();

        // Check if the step occurs in the detector volume
        if (volName == "DetI") {
            
            auto analysisManager = G4AnalysisManager::Instance();
            if (particle->GetParticleName() == "neutron") { analysisManager->FillH2(1, y, z); }

        }
        else if (volName == "Det1") {

            auto analysisManager = G4AnalysisManager::Instance();
            if (particle->GetParticleName() == "gamma") { analysisManager->FillH1(0, postkinEnergy); }
            else if (particle->GetParticleName() == "neutron") { analysisManager->FillH1(1, postkinEnergy); }

        }
        else if (volName == "Det2") {

            auto analysisManager = G4AnalysisManager::Instance();
            if (particle->GetParticleName() == "gamma") { analysisManager->FillH1(2, postkinEnergy); }
            else if (particle->GetParticleName() == "neutron") { analysisManager->FillH1(3, postkinEnergy); }

        }
        else if (volName == "Det3") {

            auto analysisManager = G4AnalysisManager::Instance();
            if (particle->GetParticleName() == "gamma") { analysisManager->FillH1(4, postkinEnergy); }
            else if (particle->GetParticleName() == "neutron") { analysisManager->FillH1(5, postkinEnergy); }

        }
        else if (volName == "Det4") {

            auto analysisManager = G4AnalysisManager::Instance();
            if (particle->GetParticleName() == "gamma") { analysisManager->FillH1(6, postkinEnergy); }
            else if (particle->GetParticleName() == "neutron") { analysisManager->FillH1(7, postkinEnergy); }

        }

        // Track processes
        const G4VProcess* process = step->GetPostStepPoint()->GetProcessDefinedStep();
        G4String processName;
        if (process) { processName = process->GetProcessName(); }
        else { processName = "none"; }

        // Neutrons

        if (volName == "Sediment" && particle->GetParticleName() == "neutron") {

            auto analysisManager = G4AnalysisManager::Instance();
			analysisManager->FillH1(10, prekinEnergy);
        }

        if (processName == "nFission") {

            // Fill H2 histogram
            //analysisManager->FillH2(1, x, y);
            // Fill H1 histogram
            //analysisManager->FillH1(8, kinEnergy);

            G4cout << "nFission event! Particle: " << particle->GetParticleName() << G4endl;

        }

        if (processName == "nCapture" || processName == "nCaptureHP") {

			auto secondary = step->GetSecondaryInCurrentStep();
            size_t size_secondary = (*secondary).size();
            G4bool fromCapture = false;

            if (size_secondary) {
                for (size_t i=0; i<(size_secondary); i++) {
                    G4ParticleDefinition* secParticle = (*secondary)[i]->GetDefinition();

                    if (secParticle->GetParticleName() == "Hg200") {
                        //G4double gammaEnergy = (*secondary)[i]->GetKineticEnergy();
                        G4cout << "nCapture event on 199Hg! Captured neutron trackID: " << trackID 
                               << G4endl;
						fromCapture = true;						
					}
				}

                if (fromCapture) {
                
                    for (size_t i=0; i<(size_secondary); i++) {
                        G4ParticleDefinition* secParticle = (*secondary)[i]->GetDefinition();
                        if (secParticle->GetParticleName() == "gamma") {
                            G4double gammaEnergy = (*secondary)[i]->GetKineticEnergy();
                            
                            auto analysisManager = G4AnalysisManager::Instance();
                            analysisManager->FillH1(9, gammaEnergy);
                        }
					}
                
                }

            }

        }

        if (G4IonTable::IsIon(particle)) {

            //G4cout << "Ion step: " << particle->GetParticleName() << " with process " << processName << G4endl;
            G4int A = particle->GetAtomicMass();

            auto analysisManager = G4AnalysisManager::Instance();
            analysisManager->FillH1(8, A);

        }
        

    }



    //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

};
