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
/// \file B4/B4a/src/DetectorConstruction.cc
/// \brief Implementation of the B4::DetectorConstruction class

#include "DetectorConstruction.hh"

#include "G4Material.hh"
#include "G4NistManager.hh"

#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Cons.hh"
#include "G4LogicalVolume.hh"
#include "G4RotationMatrix.hh"
#include "G4Transform3D.hh"
#include "G4PVPlacement.hh"
#include "G4PVReplica.hh"
#include "G4GlobalMagFieldMessenger.hh"
#include "G4AutoDelete.hh"

#include "G4GeometryManager.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4SolidStore.hh"
#include "G4RunManager.hh"

#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include "G4SDManager.hh"
#include "G4MultiFunctionalDetector.hh"
#include "G4VPrimitiveScorer.hh"
#include "G4PSPassageCellCurrent.hh"
#include "G4SDParticleWithEnergyFilter.hh"
#include "G4UnionSolid.hh"
#include "G4SubtractionSolid.hh"


namespace B4
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4ThreadLocal
G4GlobalMagFieldMessenger* DetectorConstruction::fMagFieldMessenger = nullptr;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  
    G4double clength = 1 * cm;
    
    // Define materials
    DefineMaterials();

    // Define volumes
    return DefineVolumes(clength);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::DefineMaterials()
{

    // Variables for custom definitions
    G4int ncomponents, natoms;
    G4double massfraction;

    G4double Vdens = 1.e-25 * g / cm3;
    G4double Vpres = 1.e-19 * pascal;
    G4double Vtemp = 0.1 * kelvin;

    G4double a, z;

    // G4 materials (air, concrete)
    auto nistManager = G4NistManager::Instance();
    nistManager->FindOrBuildElement("B");
    nistManager->FindOrBuildElement("Mn");
    nistManager->FindOrBuildElement("Cr");
    nistManager->FindOrBuildElement("Ni");
    nistManager->FindOrBuildElement("Al");
    nistManager->FindOrBuildElement("K");
    nistManager->FindOrBuildElement("Mg");
    nistManager->FindOrBuildElement("Na");
    nistManager->FindOrBuildElement("Ca");
    nistManager->FindOrBuildElement("Cs");
    nistManager->FindOrBuildElement("I"); 
    nistManager->FindOrBuildElement("Cd");
    nistManager->FindOrBuildElement("Te");
    G4Material* air = nistManager->FindOrBuildMaterial("G4_AIR");
    G4Material* concrete = nistManager->FindOrBuildMaterial("G4_CONCRETE");
    G4Material* lead = nistManager->FindOrBuildMaterial("G4_Pb");
    G4Material* Sn = nistManager->FindOrBuildMaterial("G4_Sn");
    G4Material* tungsten = nistManager->FindOrBuildMaterial("G4_W");
	G4Material* sodium = nistManager->FindOrBuildMaterial("G4_Na");
	G4Material* mercury = nistManager->FindOrBuildMaterial("G4_Hg");
    
    // vacuum
    G4Material* vacuum = new G4Material("vacuum", z = 1, a = 1.01 * g / mole, Vdens, kStateGas, Vtemp, Vpres);

    // graphite
    auto C = G4Element::GetElement("C");
    G4Isotope* C12 = new G4Isotope("C12", 6, 12);
    G4Element* C_grph = new G4Element("TS_C_of_Graphite", "C", ncomponents = 1);
    C_grph->AddIsotope(C12, 100 * perCent);
    G4Material* graphite = new G4Material("graphite", 2.27 * g / cm3, ncomponents = 1,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    graphite->AddElement(C_grph, natoms = 1);

    // polyethylene
    auto H = G4Element::GetElement("H");
    G4Element* H_pe = new G4Element("TS_H_of_Polyethylene", "H", 1, 1.0079 * g / mole);
    G4Material* polyethylene = new G4Material("polyethylene", 0.93 * g / cm3, ncomponents = 2,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    polyethylene->AddElement(H_pe, natoms = 4);
    polyethylene->AddElement(C, natoms = 2);

    // borated polyethylene
    auto B = G4Element::GetElement("B");
    G4Isotope* B10 = new G4Isotope("B10", 5, 10);
    G4Isotope* B11 = new G4Isotope("B11", 5, 11);
    G4Element* B_TS = new G4Element("Boron", "B", ncomponents = 2);
    B_TS->AddIsotope(B10, 10.9 * perCent);
    B_TS->AddIsotope(B11, 80.1 * perCent);
    auto O = G4Element::GetElement("O");
    G4Material* b_polyethylene = new G4Material("b_polyethylene", 0.94 * g / cm3, ncomponents = 4,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    b_polyethylene->AddElement(H_pe, 11.6 * perCent);
    b_polyethylene->AddElement(C, 61.2 * perCent);
    b_polyethylene->AddElement(B_TS, 5 * perCent);
    b_polyethylene->AddElement(O, 22.2 * perCent);

    // water
    G4Element* H_h20 = new G4Element("TS_H_of_Water", "H", 1., 1.0079 * g / mole);
    G4Material* H2O = new G4Material("water", 1.0 * g / cm3, ncomponents = 2,
        kStateLiquid, 293 * kelvin, 1 * atmosphere);
    H2O->AddElement(H_h20, natoms = 2);
    H2O->AddElement(O, natoms = 1);
    H2O->GetIonisation()->SetMeanExcitationEnergy(78.0 * eV);

    // pressurized water
    G4Material* pres_H2O = new G4Material("pres_water", 1.0 * g / cm3, ncomponents = 2,
        kStateLiquid, 593 * kelvin, 150 * bar);
    pres_H2O->AddElement(H_h20, natoms = 2);
    pres_H2O->AddElement(O, natoms = 1);
    pres_H2O->GetIonisation()->SetMeanExcitationEnergy(78.0 * eV);

    // stainless steel
    auto Mn = G4Element::GetElement("Mn");
    auto Si = G4Element::GetElement("Si");
    auto Cr = G4Element::GetElement("Cr");
    auto Ni = G4Element::GetElement("Ni");
    auto Fe = G4Element::GetElement("Fe");
    G4Material* steel = new G4Material("steel", 8.02 * g / cm3, ncomponents = 5,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    steel->AddElement(Mn, 2. * perCent);
    steel->AddElement(Si, 1. * perCent);
    steel->AddElement(Cr, 19. * perCent);
    steel->AddElement(Ni, 10. * perCent);
    steel->AddElement(Fe, 68. * perCent);

    // rock
    auto Al = G4Element::GetElement("Al");
    G4Material* rock = new G4Material("rock", 2.8 * g / cm3, ncomponents = 5);
    rock->AddElement(O, massfraction = 46.1 * perCent);
    rock->AddElement(Si, massfraction = 28.2 * perCent);
    rock->AddElement(Al, massfraction = 8.2 * perCent);
    rock->AddElement(Fe, massfraction = 5.6 * perCent);
    rock->AddElement(C, massfraction = 11.9 * perCent);

    // soil (H.Xue et al, 2020)
    auto K = G4Element::GetElement("K");
    auto Mg = G4Element::GetElement("Mg");
    auto Na = G4Element::GetElement("Na");
    auto Ca = G4Element::GetElement("Ca");
    G4Material* soil = new G4Material("soil", 1.64 * g / cm3, ncomponents = 9);
    soil->AddElement(H, massfraction = 0.556 * perCent);
    soil->AddElement(O, massfraction = 49.36 * perCent);
    soil->AddElement(K, massfraction = 2.53 * perCent);
    soil->AddElement(Mg, massfraction = 1.98 * perCent);
    soil->AddElement(Al, massfraction = 7.80 * perCent);
    soil->AddElement(Si, massfraction = 26.69 * perCent);
    soil->AddElement(Na, massfraction = 2.75 * perCent);
    soil->AddElement(Ca, massfraction = 3.51 * perCent);
    soil->AddElement(Fe, massfraction = 4.83 * perCent);

    // sandy soil (Sostero et al, 2024)
    G4Material* SiO2 = new G4Material("SiO2", 2.65 * g / cm3, ncomponents = 2);
    SiO2->AddElement(Si, natoms = 1);
    SiO2->AddElement(O, natoms = 2);
    G4Material* Al2O3 = new G4Material("Al2O3", 3.99 * g / cm3, ncomponents = 2);
    Al2O3->AddElement(Al, natoms = 2);
    Al2O3->AddElement(O, natoms = 3);
    G4Material* sandy = new G4Material("sandy", 1.43 * g / cm3, ncomponents = 2);
    sandy->AddMaterial(SiO2, massfraction = 90 * perCent);
    sandy->AddMaterial(Al2O3, massfraction = 10 * perCent);

    // CsI (detector)
    auto Cs = G4Element::GetElement("Cs");
    auto I = G4Element::GetElement("I");
    G4Material* CsI = new G4Material("cesium_iodide", 4.51 * g / cm3, ncomponents = 2,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    CsI->AddElement(Cs, natoms = 1);
    CsI->AddElement(I, natoms = 1);

    // CdTe (detector)
    auto Cd = G4Element::GetElement("Cd");
    auto Te = G4Element::GetElement("Te");
    G4Material* CdTe = new G4Material("cadmium_teluride", 5.85 * g / cm3, ncomponents = 2,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
    CdTe->AddElement(Cd, natoms = 1);
    CdTe->AddElement(Te, natoms = 1);

    // U-235
	G4Isotope* U235 = new G4Isotope("U235", 92, 235);
	G4Element* U = new G4Element("Uranium", "U", ncomponents = 1);
	U->AddIsotope(U235, 100 * perCent);
    G4Material* U_235 = new G4Material("U_235", 18.95 * g / cm3, ncomponents = 1,
		kStateSolid, 293 * kelvin, 1 * atmosphere);
	U_235->AddElement(U, natoms = 1);

    // Black powder (base)
    auto Hg = G4Element::GetElement("Hg");
	G4Isotope* Pb210 = new G4Isotope("Pb210", 82, 210);
	G4Element* Pb_BP = new G4Element("Pb_BP", "Pb", ncomponents = 1);
	Pb_BP->AddIsotope(Pb210, 100 * perCent);
	G4Material* Fe2O3 = new G4Material("Fe2O3", 5.24 * g / cm3, ncomponents = 2,
        kStateSolid, 293 * kelvin, 1 * atmosphere);
	Fe2O3->AddElement(Fe, natoms = 2);
	Fe2O3->AddElement(O, natoms = 3);
	G4Material* black_powder = new G4Material("black_powder", 6.0 * g / cm3, ncomponents = 2,
		kStateSolid, 293 * kelvin, 1 * atmosphere);
	black_powder->AddMaterial(Fe2O3, massfraction = 80.8 * perCent);
	black_powder->AddElement(C, massfraction = 19.2 * perCent);
    //black_powder->AddElement(Pb_BP, massfraction = 0.2 * perCent);

	// Sediment (black powder + mercury/Pb210)
    G4Material* sediment = new G4Material("sediment", 6.0 * g / cm3, ncomponents = 2,
		kStateSolid, 293 * kelvin, 1 * atmosphere);
	sediment->AddMaterial(black_powder, massfraction = 80 * perCent);
    sediment->AddElement(Hg, massfraction = 20 * perCent);
	//sediment->AddElement(Pb_BP, massfraction = 0.2 * perCent);


    // Print materials
    G4cout << *(G4Material::GetMaterialTable()) << G4endl;

}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::DefineVolumes(G4double length)
{

  // Get materials
  auto defaultMaterial = G4Material::GetMaterial("G4_AIR");
  auto absorberMaterial = G4Material::GetMaterial("water");
  auto detectorMaterial = G4Material::GetMaterial("cadmium_teluride");
  
  auto vacuum = G4Material::GetMaterial("vacuum");
  auto air = G4Material::GetMaterial("G4_AIR");
  auto concrete = G4Material::GetMaterial("G4_CONCRETE");
  auto rock = G4Material::GetMaterial("rock");
  auto soil = G4Material::GetMaterial("soil");
  auto sandy = G4Material::GetMaterial("sandy");
  auto Pb = G4Material::GetMaterial("G4_Pb");
  auto Sn = G4Material::GetMaterial("G4_Sn");
  auto steel = G4Material::GetMaterial("steel");
  auto polyethylene = G4Material::GetMaterial("polyethylene");
  auto b_polyethylene = G4Material::GetMaterial("b_polyethylene");
  auto graphite = G4Material::GetMaterial("graphite");
  auto H2O = G4Material::GetMaterial("water");
  auto pres_H2O = G4Material::GetMaterial("pres_water");
  auto CsI = G4Material::GetMaterial("cesium_iodide");
  auto CdTe = G4Material::GetMaterial("cadmium_teluride");
  auto U_235 = G4Material::GetMaterial("U_235");
  auto mercury = G4Material::GetMaterial("G4_Hg");
  auto black_powder = G4Material::GetMaterial("black_powder");
  auto sediment = G4Material::GetMaterial("sediment");
    

  if ( ! defaultMaterial || ! absorberMaterial || ! detectorMaterial ) {
    G4ExceptionDescription msg;
    msg << "Cannot retrieve materials already defined.";
    G4Exception("DetectorConstruction::DefineVolumes()",
      "MyCode0001", FatalException, msg);
  }


  // ------------------------ //
  // World
  // ------------------------ //
  G4double fBoxSize = 50 * cm;

  G4Box* sBox = new G4Box("world",
      fBoxSize, fBoxSize, fBoxSize);   

  G4LogicalVolume* fLBox = new G4LogicalVolume(sBox,
      vacuum, "World");

  G4VPhysicalVolume* fPBox = new G4PVPlacement(0,
      G4ThreeVector(),fLBox, "World", 0, false, 0, fCheckOverlaps);

  if (length > fBoxSize) {
      G4ExceptionDescription lmsg;
      lmsg << "Collimator length is longer than mother volume!";
      G4Exception("DetectorConstruction::DefineVolumes()",
          "MyCode000V", FatalException, lmsg);
  }



  // ------------------------ //
  // Steel pipe
  // ------------------------ //
  G4double pipeiRad = 4 * cm;
  G4double pipeoRad = 5 * cm;
  G4double pipeLength = 25 * cm;

  G4Tubs* sPipe = new G4Tubs("pipe",
      pipeiRad, pipeoRad, pipeLength, 0 * deg, 360 * deg);

  G4LogicalVolume* fLPipe = new G4LogicalVolume(sPipe,
	  steel, "Pipe");

  G4VPhysicalVolume* fPPipe = new G4PVPlacement(0,
	  G4ThreeVector(0, 0, 0), fLPipe, "Pipe", fLBox, false, 0, fCheckOverlaps);



  // ------------------------ //
  // Sediment layer (black powder)
  // ------------------------ //
  G4double sedimentThickness = 0.5 * cm;

  G4Tubs* sSed = new G4Tubs("sediment",
	  pipeiRad - sedimentThickness, pipeiRad, pipeLength, 0 * deg, 360 * deg);

  G4LogicalVolume* fLSed = new G4LogicalVolume(sSed,
	  sediment, "Sediment");

  G4VPhysicalVolume * fPSed = new G4PVPlacement(0,
	  G4ThreeVector(0, 0, 0), fLSed, "Sediment", fLBox, false, 0, fCheckOverlaps);


  // ------------------------ //
  // Moderator (ext) - block
  // ------------------------ //
  G4double modSize = 1.25 * cm;

  /*
  G4Box* sMode = new G4Box("mode",
      modSize, modSize, modSize);

  G4LogicalVolume* fLMode = new G4LogicalVolume(sMode,
	  polyethylene, "Mode");

  G4VPhysicalVolume* fPMode = new G4PVPlacement(0,
	  G4ThreeVector(-pipeoRad - modSize, 0, 0), fLMode, "Mode", fLBox, false, 0, fCheckOverlaps);
  */


  // ------------------------ //
  // Moderator (ext) - ring
  // ------------------------ //
  G4double modThickness = 7.5 * cm;
  G4double modLength = 5 * cm;

  G4Tubs* sMode = new G4Tubs("mode",
      pipeoRad, pipeoRad + modThickness, modLength, 0 * deg, 360 * deg);

  G4LogicalVolume* fLMode = new G4LogicalVolume(sMode,
      polyethylene, "Mode");

  G4VPhysicalVolume* fPMode = new G4PVPlacement(0,
      G4ThreeVector(0, 0, 0), fLMode, "Mode", fLBox, false, 0, fCheckOverlaps);

  // ------------------------ //
  // Collimator (ext)
  // ------------------------ //
  G4double collRad = 2.5 * cm;
  G4double collLength = modThickness / 2;
  G4double collThickness = 0.5 * cm;
  G4RotationMatrix* collRot = new G4RotationMatrix();
  collRot->rotateY(90 * deg);

  G4Tubs* sColl = new G4Tubs("coll",
      collRad - collThickness, collRad, collLength, 0 * deg, 360 * deg);

  G4LogicalVolume* fLColl = new G4LogicalVolume(sColl,
	  graphite, "Coll");

  G4VPhysicalVolume* fPColl = new G4PVPlacement(collRot,
      G4ThreeVector(-pipeoRad - modThickness / 2, 0, 0), fLColl, "Coll", fLMode, false, 0, fCheckOverlaps);
   

  // ------------------------ //
  // Moderator (int) - ring
  // ------------------------ //
  G4double modRad = 3 * cm;

  /*
  G4Tubs* sModi = new G4Tubs("modi",
	  modRad - modThickness/2, modRad, modSize, 0 * deg, 360 * deg);

  G4LogicalVolume* fLModi = new G4LogicalVolume(sModi,
      polyethylene, "Modi");
   */

  //G4VPhysicalVolume* fPModi = new G4PVPlacement(0,
	//  G4ThreeVector(0, 0, 0), fLModi, "Modi", fLBox, false, 0, fCheckOverlaps);


  // ------------------------ //
  // Detectors (ang)
  // ------------------------ //
  G4double detThickness = 0.5 * cm;
  G4double detDistance = modThickness + detThickness / 2;
  G4double detLength = 5 * cm;
  G4RotationMatrix* detRot_1 = new G4RotationMatrix();
  G4RotationMatrix* detRot_2 = new G4RotationMatrix();
  G4RotationMatrix* detRot_3 = new G4RotationMatrix();
  G4RotationMatrix* detRot_4 = new G4RotationMatrix();

  G4Tubs* sDet = new G4Tubs("det",
	  pipeoRad + detDistance, pipeoRad + detDistance + detThickness, detLength, 0 * deg, 45 * deg);

  G4LogicalVolume* fLDet = new G4LogicalVolume(sDet,
	  vacuum, "Det");

  detRot_1->rotateZ((45 + 45/2) * deg);
  G4VPhysicalVolume* fPDet_1 = new G4PVPlacement(detRot_1,
	  G4ThreeVector(0, 0, 0), fLDet, "Det1", fLBox, false, 0, fCheckOverlaps);

  detRot_2->rotateZ((135 + 45 / 2) * deg);
  G4VPhysicalVolume* fPDet_2 = new G4PVPlacement(detRot_2,
	  G4ThreeVector(0, 0, 0), fLDet, "Det2", fLBox, false, 0, fCheckOverlaps);

  detRot_3->rotateZ((225 + 45 / 2) * deg);
  G4VPhysicalVolume* fPDet_3 = new G4PVPlacement(detRot_3,
      G4ThreeVector(0, 0, 0), fLDet, "Det3", fLBox, false, 0, fCheckOverlaps);

  detRot_4->rotateZ((315 + 45 / 2) * deg);
  G4VPhysicalVolume* fPDet_4 = new G4PVPlacement(detRot_4,
      G4ThreeVector(0, 0, 0), fLDet, "Det4", fLBox, false, 0, fCheckOverlaps);


  // ------------------------ //
  // Detector (image)
  // ------------------------ //
  G4double detSize = 5 * cm;

  G4Box* sDetI = new G4Box("detI",
      detThickness, detSize, detSize);

  G4LogicalVolume* fLDetI = new G4LogicalVolume(sDetI,
      vacuum, "DetI");

  //G4VPhysicalVolume* fPDetI = new G4PVPlacement(0,
	//  G4ThreeVector(pipeoRad + detDistance + detThickness / 2, 0, 0), fLDetI, "DetI", fLBox, false, 0, fCheckOverlaps);

  // Visualization attributes
  fLBox->SetVisAttributes(G4VisAttributes::GetInvisible());

  fLDet->SetVisAttributes(G4VisAttributes(G4Colour(1.0, 1.0, 0.0))); // Yellow
  fLDetI->SetVisAttributes(G4VisAttributes(G4Colour(1.0, 1.0, 0.0))); // Yellow
  fLSed->SetVisAttributes(G4VisAttributes(G4Colour(1.0, 0.0, 0.0))); // Red
  fLPipe->SetVisAttributes(G4VisAttributes(G4Colour(0.8, 0.8, 0.8))); // Grey
  fLMode->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 0.8, 1.0))); // lBlue
  //fLModi->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 0.8, 1.0))); // lBlue
  fLColl->SetVisAttributes(G4VisAttributes(G4Colour(0.0, 0.0, 0.5))); // dBlue
  
  // Always return the physical World
   return fPBox;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......


void DetectorConstruction::SetSize(G4double value)
{
    clength = value;
    G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetMaterial(G4String material)
{
    //search material
    G4Material* checkMaterial = G4Material::GetMaterial(material);

    //check if valid material and update if so
    if (checkMaterial) {
        if (absorberMaterial != checkMaterial) {
            absorberMaterial = checkMaterial;
            fLShield->SetMaterial(checkMaterial);
            G4RunManager::GetRunManager()->PhysicsHasBeenModified();
        }
    } else {
        G4cout << "\n--> Warning from DetectorConstruction::SetMaterial : "
            << material << " not found" << G4endl;
    }

}


void DetectorConstruction::ConstructSDandField()
{
    // Create global magnetic field messenger.
    // Uniform magnetic field is then created automatically if
    // the field value is not zero.
    G4ThreeVector fieldValue;
    fMagFieldMessenger = new G4GlobalMagFieldMessenger(fieldValue);
    fMagFieldMessenger->SetVerboseLevel(1);

    // Register the field messenger for deleting
    G4AutoDelete::Register(fMagFieldMessenger);
}


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......



}

