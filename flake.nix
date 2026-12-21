{
  description = "open-mgdb: self-hostable, license-tiered bioinformatics database and MCP server";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixpkgs-unstable";
  };

  outputs = { self, nixpkgs }:
    let
      systems = [ "x86_64-linux" "aarch64-linux" "aarch64-darwin" "x86_64-darwin" ];
      forAllSystems = f: nixpkgs.lib.genAttrs systems (system: f system);

      foldseekSources = {
        x86_64-linux = {
          url = "https://github.com/steineggerlab/foldseek/releases/download/11-b853a93/foldseek-linux-avx2.tar.gz";
          sha256 = "322a33e62ac13b63b5f467b825c3c295b129deb4e0f0a445122478fee07859cf";
        };
        aarch64-linux = {
          url = "https://github.com/steineggerlab/foldseek/releases/download/11-b853a93/foldseek-linux-arm64.tar.gz";
          sha256 = "37fad953c984a384bcbe8039192d589db86ae0317219e8f40f96cd8928d6ac14";
        };
        aarch64-darwin = {
          url = "https://github.com/steineggerlab/foldseek/releases/download/11-b853a93/foldseek-osx-universal.tar.gz";
          sha256 = "936ba1d7cb8562ddb7f6ff05059a2a9afc68528d910df34ba1e4ef82fbe33c5c";
        };
        x86_64-darwin = {
          url = "https://github.com/steineggerlab/foldseek/releases/download/11-b853a93/foldseek-osx-universal.tar.gz";
          sha256 = "936ba1d7cb8562ddb7f6ff05059a2a9afc68528d910df34ba1e4ef82fbe33c5c";
        };
      };

      mkFoldseek = pkgs: system:
        let
          srcInfo = foldseekSources.${system};
        in
        pkgs.stdenvNoCC.mkDerivation {
          pname = "foldseek";
          version = "11-b853a93";
          src = pkgs.fetchurl {
            inherit (srcInfo) url sha256;
          };
          sourceRoot = "foldseek";
          dontConfigure = true;
          dontBuild = true;
          dontFixup = true;
          installPhase = ''
            mkdir -p "$out/bin"
            install -m 0755 bin/foldseek "$out/bin/foldseek"
          '';
          meta = with pkgs.lib; {
            description = "Fast and sensitive protein structure search (prebuilt release binary)";
            homepage = "https://github.com/steineggerlab/foldseek";
            license = licenses.gpl3Only;
            platforms = systems;
          };
        };
    in
    {
      packages = forAllSystems (system:
        let
          pkgs = import nixpkgs { inherit system; };
        in
        {
          foldseek = mkFoldseek pkgs system;
        }
      );

      devShells = forAllSystems (system:
        let
          pkgs = import nixpkgs { inherit system; };
          foldseek = mkFoldseek pkgs system;
          runtimeTools = [
            pkgs.python312
            pkgs.uv
            pkgs.mmseqs2
            foldseek
            pkgs.samtools
            pkgs.htslib
            pkgs.zstd
            pkgs.sqlite
          ];
          buildTools = [
            pkgs.hmmer
            pkgs.mafft
            pkgs.pigz
            pkgs.duckdb
            pkgs.aria2
            pkgs.rclone
            pkgs.jq
          ];
        in
        {
          # Lean shell for pulling the R2 Core snapshot and running the MCP server
          default = pkgs.mkShell {
            name = "open-mgdb";
            packages = runtimeTools;
          };

          # Full toolchain for rebuilding Core snapshots from upstream archives
          build = pkgs.mkShell {
            name = "open-mgdb-build";
            packages = runtimeTools ++ buildTools;
          };
        }
      );
    };
}
