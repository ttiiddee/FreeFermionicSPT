#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# This file runs package tests. It is also referenced in the package
# metadata in PackageInfo.g.
#
LoadPackage( "freefermionicSPT" );

TestDirectory(DirectoriesPackageLibrary( "freefermionicSPT", "tst" ),
  rec(exitGAP := true));

FORCE_QUIT_GAP(1); # if we ever get here, there was an error
