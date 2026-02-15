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
                  rev = "dd6ed3a687a2d7327bb28ca46725a0a203eb2a19";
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
