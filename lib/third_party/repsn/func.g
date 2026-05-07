#############################################################################
##
##  This file contains code extracted from the official GAP package 'Repsn'.
##  Original Author: Vahid Dabbaghian
##  Maintainer: The GAP Team
##  Source: https://github.com/gap-packages/repsn
##  Original License: GPL-2.0-or-later
##
##  Copyright (C) Vahid Dabbaghian and the GAP Team
##
##  Note: This file was extracted and integrated into the [freefermionicSPT] package 
##  to minimize dependencies. 
##
##  Modified by [Tian Yuan] on [2026-04-02].
##  [The variable name PSubgroups is modified to RepsnPSubgroups. It conflicts with the package Poset.]
##

DeclareGlobalFunction( "AlphaRepsn" );
DeclareGlobalFunction( "LinearConstituentWithMultiplicityOne" );
DeclareGlobalFunction( "IsCharacterSubgroup" );
DeclareGlobalFunction( "CharacterSubgroupLinearConstituent" );
DeclareGlobalFunction( "MatrixRepsn" );
DeclareGlobalFunction( "CharacterSylowSubgroup" );
DeclareGlobalFunction( "RepresentationMatrixGenerators" );
DeclareGlobalFunction( "CharacterSubgroup" );
DeclareGlobalFunction( "CharacterSubgroupRepresentation" );
DeclareGlobalFunction( "InducedSubgroupRepresentation" );
DeclareGlobalFunction( "ModuleBasis" );
DeclareGlobalFunction( "ExtendedRepresentation" );
DeclareGlobalFunction( "ExtendedRepresentationNormal" );
DeclareGlobalFunction( "AddToSubgpList" );
DeclareGlobalFunction( "MinimalNormalSubgps" );
DeclareGlobalFunction( "ReducedSubgroupCharacter" );
DeclareGlobalFunction( "EquivalentRepresentation" );
DeclareGlobalFunction( "RepsnPSubgroups" );
DeclareGlobalFunction( "StandardSubgroups" );
DeclareGlobalFunction( "AllCharacterStandardSubgroups" );
DeclareGlobalFunction( "AllCharacterPSubgroups" );
DeclareGlobalFunction( "AllCharacterSubgroups" );
DeclareGlobalFunction( "CoversOfAlternatingGroupsRepresentation" );
DeclareGlobalFunction( "CoversOfU43Representation" );
DeclareGlobalFunction( "CoversOfO73Representation" );
DeclareGlobalFunction( "CoversOfU62Representation" );
DeclareGlobalFunction( "PerfectAbelianSocleRepresentation" );
DeclareGlobalFunction( "PerfectRepresentation" );
DeclareGlobalFunction( "IrreducibleAffordingRepresentation" );
DeclareGlobalFunction( "IsAffordingRepresentation" );
DeclareGlobalFunction( "DiagonalBlockMatrix" );
DeclareGlobalFunction( "ConstituentsOfRepresentation" );
DeclareGlobalFunction( "EquivalentBlockRepresentation" );
DeclareGlobalFunction( "IsReducibleRepresentation" );
## New to REPSN 3.0.1
DeclareGlobalFunction( "ProjectiveReps" );
DeclareGlobalFunction( "GeneratorsProjective" );
DeclareGlobalFunction( "FilteringCharacters" );
DeclareGlobalFunction( "IrrRepsNotPrime" );
DeclareGlobalFunction( "GallagherRepsn" );
DeclareGlobalFunction( "SocleMoreComponents" );
