-- xmake build for cchem — pure C11 cheminformatics library & CLI.
--
-- Mirrors CMakeLists.txt. Quick start:
--
--   xmake f -m release              # configure (release is default)
--   xmake                           # build cchem_lib + cchem CLI
--   xmake f --tests=y && xmake      # build the C test suite
--   xmake test                      # run all C tests
--   xmake f --cairo=n && xmake      # minimal build without Cairo/libjpeg
--   xmake f --native_arch=n && xmake # portable binary (no -march=native)

set_project("cchem")
set_version("2.0.0")
set_xmakever("2.8.0")
set_languages("c11")

add_rules("mode.debug", "mode.release", "mode.releasedbg")

local GCC_LIKE = not is_plat("windows")
local IS_ARM64 = is_arch("arm64", "arm64-v8a", "aarch64")
local IS_X64   = is_arch("x86_64", "x64")
local IS_X86   = is_arch("i386", "x86")

--------------------------------------------------------------------------------
-- Build options (parallel to CMakeLists.txt)
--------------------------------------------------------------------------------

option("cairo")
    set_default(true)
    set_showmenu(true)
    set_description("Build with Cairo + libjpeg support for 2D/3D depiction")
option_end()

option("native_arch")
    set_default(true)
    set_showmenu(true)
    set_description("Optimize for native CPU architecture (-march=native)")
option_end()

option("sanitizers")
    set_default(false)
    set_showmenu(true)
    set_description("Enable AddressSanitizer and UBSan (Debug builds only)")
option_end()

option("tests")
    set_default(false)
    set_showmenu(true)
    set_description("Build C unit test executables")
option_end()

--------------------------------------------------------------------------------
-- Dependencies
--------------------------------------------------------------------------------

package("carquet")
    set_homepage("https://github.com/Vitruves/carquet")
    set_description("Pure C Apache Parquet library")
    set_license("MIT")

    add_urls("https://github.com/Vitruves/carquet.git")
    add_versions("0.9.2", "de33c85c320ccff1b9a90d4fb2af33a4f6d87513")

    add_deps("zstd", "zlib", "lz4")

    on_install("linux", "macosx", "windows", function (package)
        local configs = {
            "--cli=n",
            "--tests=n",
            "--examples=n",
            "--benchmarks=n",
            "--interop=n",
            "--fuzz=n",
            "--brotli=n",
            "--openmp=n",
            "--shared=" .. (package:config("shared") and "y" or "n"),
        }
        import("package.tools.xmake").install(package, configs)
    end)

    on_test(function (package)
        assert(package:has_cfuncs("carquet_version", {includes = "carquet/carquet.h"}))
    end)
package_end()

add_requires("carquet 0.9.2", {configs = {shared = false}})

if has_config("cairo") then
    if is_plat("windows") then
        add_requires("cairo", "libjpeg-turbo", {optional = true})
    else
        add_requires("pkgconfig::cairo", {alias = "cairo", optional = true})
        add_requires("pkgconfig::libjpeg", {alias = "libjpeg", optional = true})
    end
end

--------------------------------------------------------------------------------
-- Platform & compiler flags
--------------------------------------------------------------------------------

if is_plat("windows") then
    add_defines("_CRT_SECURE_NO_WARNINGS", "_USE_MATH_DEFINES", "_CRT_NONSTDC_NO_DEPRECATE")
elseif is_plat("macosx") then
    add_defines("_DARWIN_C_SOURCE")
else
    add_defines("_GNU_SOURCE")
end

if GCC_LIKE then
    add_cflags("-Wall", "-Wextra", "-Wpedantic", "-Wformat=2", "-Wno-unused-parameter", "-Wno-sign-compare")

    if is_mode("debug") then
        if has_config("sanitizers") then
            add_cflags("-fsanitize=address,undefined", "-fno-omit-frame-pointer")
            add_ldflags("-fsanitize=address,undefined")
        end
    else
        add_cflags("-fno-strict-aliasing", "-funroll-loops", "-ftree-vectorize")
        if has_config("native_arch") then
            add_cflags("-march=native", "-mtune=native")
        else
            if IS_ARM64 then
                if is_plat("macosx") then
                    add_cflags("-mcpu=apple-m1")
                else
                    add_cflags("-march=armv8.2-a+fp16+dotprod")
                end
            elseif IS_X64 then
                add_cflags("-march=x86-64-v2")
            elseif IS_X86 then
                add_cflags("-march=i686", "-msse2")
            end
        end
    end

    if is_plat("macosx") then
        add_ldflags("-Wl,-w")
    elseif is_plat("linux") and not is_mode("debug") then
        add_ldflags("-Wl,-O1", "-Wl,--as-needed")
    end
else
    add_cflags("/W4", "/wd4100", "/wd4244", "/wd4267")
    if not is_mode("debug") then
        add_cflags("/O2", "/Oi", "/Ot", "/fp:precise")
        if IS_X64 and has_config("native_arch") then
            add_cflags("/arch:AVX2")
        elseif IS_X86 and has_config("native_arch") then
            add_cflags("/arch:SSE2")
        end
    end
end

--------------------------------------------------------------------------------
-- Core static library: cchem_lib
--------------------------------------------------------------------------------

local CORE_SOURCES = {
    "src/cchem_api.c",
    "src/canonicalizer/atom.c",
    "src/canonicalizer/bond.c",
    "src/canonicalizer/molecule.c",
    "src/canonicalizer/lexer.c",
    "src/canonicalizer/parser.c",
    "src/canonicalizer/invariant.c",
    "src/canonicalizer/canon.c",
    "src/canonicalizer/smiles_writer.c",
    "src/canonicalizer/ring_finder.c",
    "src/canonicalizer/aromaticity.c",
    "src/canonicalizer/stereo.c",
    "src/canonicalizer/sanitize.c",
    "src/utils/memory.c",
    "src/utils/threading.c",
    "src/utils/csv.c",
    "src/utils/output.c",
    "src/utils/progress.c",
    "src/splitter/splitter.c",
    "src/descriptors/registry.c",
    "src/descriptors/chemistry.c",
    "src/descriptors/properties.c",
    "src/descriptors/stereocenters.c",
    "src/descriptors/distances.c",
    "src/descriptors/charges.c",
    "src/descriptors/qsar.c",
    "src/descriptors/counts.c",
    "src/descriptors/logp.c",
    "src/descriptors/ratios.c",
    "src/descriptors/electronic.c",
    "src/descriptors/steric.c",
    "src/descriptors/energetics.c",
    "src/descriptors/bitstring.c",
    "src/descriptors/acidbase.c",
    "src/descriptors/solubility.c",
    "src/descriptors/topology.c",
    "src/descriptors/fractional.c",
    "src/descriptors/hash.c",
    "src/descriptors/graph.c",
    "src/descriptors/autocorrelations.c",
    "src/descriptors/logd74.c",
    "src/descriptors/functional.c",
    "src/descriptors/pharmacophore.c",
    "src/descriptors/mqn.c",
    "src/descriptors/mlfer.c",
    "src/descriptors/pharm2d.c",
    "src/descriptors/wavefp.c",
    "src/descriptors/autocorr2d_fp.c",
    "src/descriptors/fast_linalg.c",
    "src/descriptors/medchem.c",
    "src/descriptors/general_ext.c",
    "src/descriptors/adme_ext.c",
    "src/descriptors/physchem_graph.c",
    "src/descriptors/pi_response.c",
    "src/descriptors/noncovalent.c",
    "src/descriptors/qsar_classic.c",
    "src/descriptors/qsar_classic2.c",
    "src/descriptors/qsar_simd.c",
    "src/descriptors/qsar_orig.c",
    "src/descriptors/qsar_bitopic.c",
    "src/descriptors/qsar_tensor.c",
    "src/descriptors/qsar_physics.c",
    "src/descriptors/qsar_infogeo.c",
    "src/descriptors/qsar_binding.c",
    "src/descriptors/qsar_topo_fields.c",
    "src/descriptors/qsar_frontier.c",
    "src/descriptors/qsar_context.c",
    "src/descriptors/qsar_frontier2.c",
    "src/descriptors/qsar_chemphys.c",
    "src/descriptors/rdkit_classic.c",
    "src/descriptors/rdkit_fragments.c",
    "src/descriptors/qsar_bitgraph.c",
    "src/descriptors/qed.c",
    "src/descriptors/estate.c",
    "src/descriptors/vsa.c",
    "src/descriptors/chi.c",
    "src/descriptors/atompairs.c",
    "src/descriptors/spectrum.c",
    "src/descriptors/bcut.c",
    "src/descriptors/zagreb.c",
    "src/descriptors/infocontent.c",
    "src/descriptors/walkcounts.c",
    "src/descriptors/estate_sums.c",
    "src/descriptors/eta.c",
    "src/descriptors/ringcomplexity.c",
    "src/descriptors/cpsa.c",
    "src/descriptors/moments.c",
    "src/descriptors/aromatic.c",
    "src/descriptors/atompairs_ext.c",
    "src/descriptors/framework.c",
    "src/descriptors/constitutional.c",
}

local DEPICTOR_SOURCES = {
    "src/depictor/types.c",
    "src/depictor/colors.c",
    "src/depictor/coords2d.c",
    "src/depictor/layout_utils.c",
    "src/depictor/ring_systems.c",
    "src/depictor/ring_templates.c",
    "src/depictor/ring_placement.c",
    "src/depictor/chain_placement.c",
    "src/depictor/collision.c",
    "src/depictor/force_directed.c",
    "src/depictor/coords3d.c",
    "src/depictor/render.c",
    "src/depictor/depictor.c",
    "src/depictor/mmff94_typing.c",
    "src/depictor/mmff94_charges.c",
    "src/depictor/mmff94_energy.c",
}

target("cchem_lib")
    set_kind("static")
    add_includedirs("include", {public = true})
    add_headerfiles("include/(cchem/**.h)")
    add_files(CORE_SOURCES)
    if not is_plat("windows") then
        add_syslinks("m", "pthread", {public = true})
    end
    if has_config("cairo") then
        add_packages("cairo", is_plat("windows") and "libjpeg-turbo" or "libjpeg", {public = true})
        on_load(function (target)
            if target:pkg("cairo") and target:pkg(is_plat("windows") and "libjpeg-turbo" or "libjpeg") then
                target:add("defines", "HAVE_CAIRO=1")
                target:add("files", DEPICTOR_SOURCES)
            end
        end)
    end
target_end()

--------------------------------------------------------------------------------
-- CLI executable: cchem
--------------------------------------------------------------------------------

target("cchem")
    set_kind("binary")
    set_default(true)
    add_deps("cchem_lib")
    add_packages("carquet")
    add_files(
        "src/main.c",
        "src/commands/cli_style.c",
        "src/commands/table.c",
        "src/commands/cmd_canonicalize.c",
        "src/commands/cmd_validate.c",
        "src/commands/cmd_compute.c",
        "src/commands/cmd_split.c",
        "src/commands/cmd_mol.c",
        "src/commands/cmd_fp.c",
        "src/commands/cmd_completions.c"
    )
    if has_config("cairo") then
        add_packages("cairo", is_plat("windows") and "libjpeg-turbo" or "libjpeg")
        on_load(function (target)
            if target:pkg("cairo") and target:pkg(is_plat("windows") and "libjpeg-turbo" or "libjpeg") then
                target:add("defines", "HAVE_CAIRO=1")
                target:add("files", "src/commands/cmd_depict.c")
            end
        end)
    end
    add_installfiles("LICENSE", "pycchem/LICENSE-RDKit.txt", "pycchem/LICENSE-Mordred.txt", "pycchem/LICENSE-xxHash.txt",
        {prefixdir = "share/licenses/cchem"})
target_end()

--------------------------------------------------------------------------------
-- C unit tests (enable with `xmake f --tests=y && xmake && xmake test`)
--------------------------------------------------------------------------------

if has_config("tests") then
    local C_TESTS = {
        "test_lexer",
        "test_parser",
        "test_molecule",
        "test_canon",
        "test_integration",
        "test_stereo",
        "test_descriptors",
        "test_qsar",
        "test_mlfer",
        "test_fingerprints",
        "test_medchem",
        "test_general_ext",
        "test_adme_ext",
        "test_physchem_graph",
        "test_noncovalent",
        "test_qsar_classic",
        "test_qsar_classic2",
        "test_qsar_simd",
        "test_qsar_orig",
        "test_qsar_bitopic",
        "test_qsar_tensor",
        "test_qsar_physics",
        "test_qsar_infogeo",
        "test_qsar_binding",
        "test_qsar_topo_fields",
        "test_qsar_frontier",
        "test_qsar_frontier2",
        "test_qsar_chemphys",
        "test_qsar_context",
        "test_pi_response",
        "test_rdkit_classic",
        "test_qsar_bitgraph",
        "test_descriptors_extended",
        "test_sanitize",
    }

    for _, name in ipairs(C_TESTS) do
        target(name)
            set_kind("binary")
            set_default(false)
            add_deps("cchem_lib")
            add_files("tests/" .. name .. ".c")
            add_tests("default")
        target_end()
    end

    if has_config("cairo") then
        for _, name in ipairs({"test_mmff94", "test_depictor"}) do
            target(name)
                set_kind("binary")
                set_default(false)
                add_deps("cchem_lib")
                add_files("tests/" .. name .. ".c")
                after_load(function (target)
                    if target:dep("cchem_lib"):pkg("cairo") then
                        target:add("tests", "default")
                    else
                        target:set("enabled", false)
                    end
                end)
            target_end()
        end
    end
end
