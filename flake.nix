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
        # The pinned nixpkgs marks the archived httpgd release as broken.
        httpgd = pkgs.rPackages.buildRPackage {
          name = "httpgd-2.0.4";
          src = pkgs.fetchurl {
            url = "https://cran.r-project.org/src/contrib/Archive/httpgd/httpgd_2.0.4.tar.gz";
            hash = "sha256-fiWhEXviSyAdzzoZWH6SpmkXKXc/OYkb/1kO3wJdP0k=";
          };
          propagatedBuildInputs = with pkgs.rPackages; [ AsioHeaders cpp11 unigd ];
        };
        # vscode-R checks the source revision recorded in its bundled sess package.
        vscodeRVersion = "3.4.0";
        sess = pkgs.rPackages.buildRPackage {
          name = "sess-${vscodeRVersion}";
          src = pkgs.fetchurl {
            name = "vscode-R-${vscodeRVersion}.zip";
            url = "https://github.com/REditorSupport/vscode-R/releases/download/v${vscodeRVersion}/r-${vscodeRVersion}.vsix";
            hash = "sha256-zKEvWXHMBWjXqgQWGGWltnRQONgCQbyXyvFmlFynf10=";
          };
          nativeBuildInputs = [ pkgs.unzip ];
          sourceRoot = "extension/dist/resources/sess";
          propagatedBuildInputs = with pkgs.rPackages; [ processx later jsonlite ];
        };
      in
      {
        devShells.default = pkgs.mkShell {
          env.R_LIBS_USER = "./.Rlib";
          packages =
            with pkgs;
            [
              R
              radian
              sess
              httpgd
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
