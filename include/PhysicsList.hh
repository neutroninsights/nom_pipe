
#ifndef PhysicsList_h
#define PhysicsList_h 1

#include "G4VModularPhysicsList.hh"
#include "globals.hh"

class G4VPhysicsConstructor;

//................................................

class PhysicsList : public G4VModularPhysicsList
{
public:
	PhysicsList();
	~PhysicsList();

public:
	virtual void ConstructParticle();
	virtual void ConstructProcess() override;

private:
	G4VPhysicsConstructor* fEmPhysicsList = nullptr;
};

#endif