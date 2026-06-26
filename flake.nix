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
              radian
              quarto
              pandoc
              air-formatter
              texliveFull
              imagemagick
              poppler
            ]
            ++ (with rPackages; [
              lmtp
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
              visNetwork
              rms
              simcausal
              haven
              SuperLearner
              earth
              tibble
              gt
              dplyr
              magick
              pdftools
              ranger
              xgboost
              patchwork
              mgcv
              gtsummary
              ife
              ggthemes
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
