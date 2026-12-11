{
  description = "Shared tests and data for sch-core";

  inputs = {
    mc-rtc-nix.url = "github:mc-rtc/nixpkgs";
    flake-parts.follows = "mc-rtc-nix/flake-parts";
    systems.follows = "mc-rtc-nix/systems";

    ccache-trigger.url = "github:boolean-option/true";
  };

  outputs =
    inputs:
    inputs.flake-parts.lib.mkFlake { inherit inputs; } (
      { lib, ... }:
      {
        systems = import inputs.systems;
        imports = [
          inputs.mc-rtc-nix.flakeModule
          {
            # Configuration for the mc-rtc-nix module
            # Activate overlays, disable ros, etc
            mc-rtc-nix = {
              overlays.ccache = inputs.ccache-trigger.value;
            };

            # If you need a superbuild environment configure it here
            mc-rtc-superbuild = { };

            # Override dependencies with flakoboros module
            flakoboros = {
              packages.sch-shared-tests =
                { lib, stdenv }:
                stdenv.mkDerivation {
                  pname = "sch-shared-tests";
                  version = "0.0.0";
                  src = lib.cleanSource ./.;

                  dontConfigure = true;
                  dontBuild = true;
                  dontCheck = true;

                  installPhase = ''
                    mkdir -p "$out"
                    cp -r data examples tests "$out/"
                  '';
                };
            };
          }
        ];
      }
    );
}
