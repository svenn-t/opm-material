// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
This file is part of the Open Porous Media project (OPM).

OPM is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 2 of the License, or
(at your option) any later version.

OPM is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with OPM.  If not, see <http://www.gnu.org/licenses/>.

Consult the COPYING file in the top-level source directory of this
module for the precise wording of the license and the list of
copyright holders.
*/
/*!
* \file
* 
* \brief Program to test Reaktoro chemical equilibrium solver
*/
#include "config.h"

#include <opm/material/constraintsolvers/ReaktoroChemicalEquilibrium.hpp>

#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/material/fluidsystems/H2ON2FluidSystem.hpp>


template <class Scalar>
void ReaktoroTest()
{
    // Typedef fluid systems and state
    typedef Opm::H2ON2FluidSystem<Scalar> FluidSystem;
    typedef Opm::CompositionalFluidState<Scalar, FluidSystem> FluidState;
    enum { numComponents = FluidSystem::numComponents };
    typedef Dune::FieldVector<Scalar, numComponents> ComponentVector;
    typedef typename FluidSystem::template ParameterCache<typename FluidState::Scalar> ParameterCache;

    // Initialize tables inside the H2O-N2 fluid system
    Scalar T = 293.15;
    Scalar Tmin = T - 1.0;
    Scalar Tmax = T + 1.0;
    unsigned nT = 3;

    Scalar pmin = 0.0;
    Scalar pmax = 1.25 * 2e6;
    unsigned np = 100;

    FluidSystem::init(Tmin, Tmax, nT, pmin, pmax, np);

    // Set up fluid state
    FluidState fs;

    Scalar p = 1e5;
    fs.setPressure(0, p);
    fs.setPressure(1, p);

    fs.setTemperature(T);

    // Set up moles of H2O and N2
    ComponentVector mole;  //
    // mole[0] = 1.0 / FluidSystem::molarMass(0);  // H2O(aq)
    // mole[1] = 0.25 / FluidSystem::molarMass(1);  // N2(aq)
    mole[0] = 1371.37;
    mole[1] = 13.8522;

    // Run Reaktoro equilibrium solver
    ParameterCache paramCache;
    typedef Opm::ReaktoroChemicalEquilibrium<Scalar, FluidSystem> ReaktoroChemicalEquilibrium;
    ReaktoroChemicalEquilibrium::solve(fs, paramCache, mole);

    // Print results to screen
    std::cout << "Sw = " << fs.saturation(0) << std::endl;
    std::cout << "Sg = " << fs.saturation(1) << std::endl;
    std::cout << "rhow = " << fs.density(0) << std::endl;
    std::cout << "rhog = " << fs.density(1) << std::endl;
}

int main(int argc, char **argv)
{
    ReaktoroTest<double>();

    return 0;
}