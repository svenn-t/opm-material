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
* \copydoc Opm::ReaktoroChemicalEquilibrium
*/
#ifndef OPM_REAKTORO_CHEMICAL_EQUILIBRIUM_HPP
#define OPM_REAKTORO_CHEMICAL_EQUILIBRIUM_HPP

#include <Reaktoro/Reaktoro.hpp>

#include <dune/common/fvector.hh>

namespace Opm {

/*!
* \brief Calculates the chemical equilibrium using Gibbs energy minimization from Reaktoro
*/
template <class Scalar, class FluidSystem, class Evaluation = Scalar>
class ReaktoroChemicalEquilibrium
{
    enum { numComponents = FluidSystem::numComponents };
    enum { numPhases = FluidSystem::numPhases };

public:
    typedef Dune::FieldVector<Evaluation, numComponents> ComponentVector;

    template <class FluidState, class ParameterCache>
    static void solve(FluidState& fluidState,
                      ParameterCache& paramCache,
                      ComponentVector& mole)
    {
        // Check if FluidState and Evaluation is the same
        static_assert(std::is_same<typename FluidState::Scalar, Evaluation>::value,
                      "The scalar type of the fluid state must be 'Evaluation'");
        
        // 
        // Reaktoro chemical equilibrium 
        // 
        // Select database
        static auto database = Reaktoro::SupcrtDatabase("supcrtbl");

        // Setup aqueous and gaseous phase
        static auto aqPhase = Reaktoro::AqueousPhase("H2O(aq) N2(aq)");
        static auto gasPhase = Reaktoro::GaseousPhase("H2O(g) N2(g)");
        
        // Set up chemical system and state
        static auto system = Reaktoro::ChemicalSystem(database, aqPhase, gasPhase);
        auto state = Reaktoro::ChemicalState(system);

        // Initialize equilibrium solver
        static auto solver = Reaktoro::EquilibriumSolver(system);

        // Solve equilibrium problem with Reaktoro
        try{
            // Temperature and pressure
            state.temperature(fluidState.temperature(0), "kelvin");
            state.pressure(fluidState.pressure(0), "Pa");
            
            // Initial state 
            state.set("H2O(aq)", mole[0], "mol");
            state.set("N2(aq)", mole[1], "mol");

            // Solve GEM problem
            // std::cout << "BEFORE" << std::endl;
            // std::cout << state << std::endl;
            solver.solve(state);
            // std::cout << "AFTER" << std::endl;
            // std::cout << state << std::endl;
        }
        catch (std::exception& e) {
            std::cout << "\n\nReaktoro failed with initial state : " << std::endl;
            std::cout << state << std::endl;
            std::cout << "and exception : " << std::endl;
            std::cout << e.what() << std::endl;
            throw std::runtime_error("Abort Reaktoro calculations!");
        }

        // 
        // Update fluid state quantities
        // 
        // Saturations
        const auto& props = state.props();
        Scalar sw = props.phaseProps(0).volume() / props.volume();
        fluidState.setSaturation(0, sw);
        fluidState.setSaturation(1, 1.0 - sw);

        // Mole fractions
        const auto& aqMoleFractions = props.phaseProps(0).speciesMoleFractions();
        fluidState.setMoleFraction(0, 0, aqMoleFractions.data()[0][0]);
        fluidState.setMoleFraction(0, 1, aqMoleFractions.data()[1][0]);
        
        const auto& gasMoleFractions = props.phaseProps(1).speciesMoleFractions();
        fluidState.setMoleFraction(1, 0, gasMoleFractions.data()[0][0]);
        fluidState.setMoleFraction(1, 1, gasMoleFractions.data()[1][0]);

        // Densities
        paramCache.updatePhase(fluidState, 0);
        const Scalar rhow = FluidSystem::density(fluidState, paramCache, 0);
        fluidState.setDensity(0, rhow);

        paramCache.updatePhase(fluidState, 1);
        const Scalar rhog = FluidSystem::density(fluidState, paramCache, 1);
        fluidState.setDensity(1, rhog);
    }

};  // class ReaktoroChemicalEquilibrium

}  // namespace Opm
#endif