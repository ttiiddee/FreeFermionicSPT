#
# freefermionicSPT: For algebras and representations related to free fermionic SPT.
#
# This file contains package meta data. For additional information on
# the meaning and correct usage of these fields, please consult the
# manual of the "Example" package as well as the comments in its
# PackageInfo.g file.
#
SetPackageInfo( rec(

PackageName := "freefermionicSPT",
Subtitle := "For algebras and representations related to free fermionic SPT.",
Version := "0.1",
Date := "01/10/2025", # dd/mm/yyyy format
License := "GPL-3.0-or-later",

Persons := [
  rec(
    FirstNames := "Tian",
    LastName := "Yuan",
    #WWWHome := TODO,
    Email := "ttiiddee@foxmail.com",
    IsAuthor := true,
    IsMaintainer := true,
    #PostalAddress := TODO,
    #Place := TODO,
    Institution := "Fudan University",
  ),
],

SourceRepository := rec(
    Type := "git",
    URL := "https://github.com/ttiiddee/freefermionicSPT",
),
IssueTrackerURL := Concatenation( ~.SourceRepository.URL, "/issues" ),
PackageWWWHome  := "https://ttiiddee.github.io/freefermionicSPT/",
PackageInfoURL  := Concatenation( ~.PackageWWWHome, "PackageInfo.g" ),
README_URL      := Concatenation( ~.PackageWWWHome, "README.md" ),
ArchiveURL      := Concatenation( ~.SourceRepository.URL,
                                 "/releases/download/v", ~.Version,
                                 "/", ~.PackageName, "-", ~.Version ),

ArchiveFormats := ".tar.gz",

AbstractHTML   :=  "",

PackageDoc := rec(
  BookName  := "freefermionicSPT",
  ArchiveURLSubset := ["doc"],
  HTMLStart := "doc/chap0_mj.html",
  PDFFile   := "doc/manual.pdf",
  SixFile   := "doc/manual.six",
  LongTitle := "For algebras and representations related to free fermionic SPT.",
),

Dependencies := rec(
  GAP := ">= 4.13",
  NeededOtherPackages := [ ["fgab", ">=0.0"], ["HAP", ">=1.11.13"], ["posets", ">=0.0"], ["json", ">=0.0"], ["Alnuth", ">=0.0"] ],
  SuggestedOtherPackages := [ ],
  ExternalConditions := [ ],
),

AvailabilityTest := ReturnTrue,

#TestFile := "tst/testall.g",

#Keywords := [ "TODO" ],

));


