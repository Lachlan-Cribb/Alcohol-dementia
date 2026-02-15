{
  outputs =
    {
      nixpkgs,
      flake-utils,
      ...
    }:
    flake-utils.lib.eachDefaultSystem (
      system:
      let
        pkgs = nixpkgs.legacyPackages.${system};
      in
      {
        devShells.default = pkgs.mkShell {
          env.R_LIBS_USER = "./.Rlib";
          packages =
            with pkgs;
            [
              R
              quarto
              air-formatter
              texliveFull
            ]
            ++ (with rPackages; [
              (pkgs.rPackages.buildRPackage {
                name = "httpgd";
                src = pkgs.fetchFromGitHub {
                  owner = "nx10";
                  repo = "httpgd";
                  rev = "805a667c3e7edcc3bc63bdc4d70b82f8989c9a40";
                  sha256 = "sha256-vs6MTdVJXhTdzPXKqQR+qu1KbhF+vfyzZXIrFsuKMtU=";
                };
                propagatedBuildInputs = with pkgs.rPackages; [
                  unigd
                  cpp11
                  AsioHeaders
                  testthat
                  xml2
                  knitr
                  future
                  rmarkdown
                  covr
                  httr
                  jsonlite
                ];
              })
              (pkgs.rPackages.buildRPackage {
                name = "lmtp";
                src = pkgs.fetchFromGitHub {
                  owner = "Lachlan-Cribb";
                  repo = "lmtp";
                  rev = "805a667c3e7edcc3bc63bdc4d70b82f8989c9a40";
                  sha256 = "sha256-Kh+Lggf6Ujr3/ZDi9FQNIERmwsErm1G9VdjBKwJpED4=";
                };
                propagatedBuildInputs = with pkgs.rPackages; [
                  (pkgs.rPackages.buildRPackage {
                    name = "mlr3superlearner";
                    src = pkgs.fetchFromGitHub {
                      owner = "nt-williams";
                      repo = "mlr3superlearner";
                      rev = "e56a4cbc29e6858ec045fdaf3423de6a3e43a330";
                      sha256 = "sha256-N+1WvLnwq1Z6cZmf3w8zeX3Qha1NLbdOpm2u3YcK4Lg=";
                    };
                    propagatedBuildInputs = with pkgs.rPackages; [
                      checkmate
                      lgr
                      mlr3
                      data_table
                      purrr
                      cli
                      glmnet
                      mlr3learners
                    ];
                  })
                  nnls
                  cli
                  R6
                  generics
                  origami
                  future
                  progressr
                  data_table
                  checkmate
                  SuperLearner
                  isotone
                  ife
                  lifecycle
                ];
              })
              quarto
              languageserver
              dotenv
              here
              targets
              tarchetypes
              crew
              data_table
              ggplot2
              qs2
              lmtp
              dosearch
              mice
              bayesplot
              glmnet
              earth
              polspline
              gam
              arm
              gfoRmula
              visNetwork
              rms
              simcausal
              haven
              ranger
            ]);
        };
      }
    );

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    systems.url = "github:nix-systems/default";
    flake-utils = {
      url = "github:numtide/flake-utils";
      inputs.systems.follows = "systems";
    };
  };
}
