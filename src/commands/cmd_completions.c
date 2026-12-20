/**
 * @file cmd_completions.c
 * @brief Shell completion generator for bash, zsh, fish, and powershell
 */

#include "cchem/compat.h"
#include "cchem/utils/commands.h"
#include "cli_style.h"

void print_completions_usage(const char* prog_name) {
    cli_print_usage(prog_name, "completions", "<SHELL>");
    cli_print_description("Generate shell completion scripts for cchem.");

    cli_print_section("Arguments");
    cli_print_option("SHELL", NULL, "Target shell: bash, zsh, fish, powershell");

    cli_print_section("Options");
    cli_print_option("-h, --help", NULL, "Show this help message and exit");

    cli_print_section("Examples");
    cli_print_example(prog_name, "completions bash >> ~/.bashrc", "Install bash completions");
    cli_print_example(prog_name, "completions zsh > ~/.zsh/completions/_cchem", "Install zsh completions");
    cli_print_example(prog_name, "completions fish > ~/.config/fish/completions/cchem.fish", "Install fish completions");
    cli_print_example(prog_name, "completions powershell | Out-String | Invoke-Expression", "Enable in PowerShell");
}

static void print_chunks(const char* const* chunks) {
    for (size_t i = 0; chunks[i]; i++) {
        fputs(chunks[i], stdout);
    }
}

static void print_bash_completions(void) {
    static const char* const chunks[] = {
        "# Bash completion for cchem\n"
        "# Enable with: eval \"$(cchem completions bash)\"\n"
        "_cchem_completions() {\n"
        "    local cur prev words cword\n"
        "    if declare -F _init_completion >/dev/null 2>&1; then\n"
        "        _init_completion || return\n"
        "    else\n"
        "        cur=\"${COMP_WORDS[COMP_CWORD]}\"\n"
        "        prev=\"${COMP_WORDS[COMP_CWORD-1]}\"\n"
        "        words=(\"${COMP_WORDS[@]}\")\n"
        "        cword=$COMP_CWORD\n"
        "    fi\n"
        "\n"
        "    local commands=\"canonicalize validate sanitize tautomers compare scaffold compute fingerprint similarity split depict info completions version help\"\n"
        "    local cmd=\"\"\n"
        "    local i\n"
        "    for ((i=1; i < cword; i++)); do\n"
        "        case \"${words[i]}\" in\n"
        "            -*) ;;\n"
        "            *) cmd=\"${words[i]}\"; break ;;\n"
        "        esac\n"
        "    done\n"
        "\n"
        "    if [[ -z \"$cmd\" ]]; then\n"
        "        if [[ \"$cur\" == -* ]]; then\n"
        "            COMPREPLY=( $(compgen -W \"-h --help -V --version\" -- \"$cur\") )\n"
        "        else\n"
        "            COMPREPLY=( $(compgen -W \"$commands\" -- \"$cur\") )\n"
        "        fi\n"
        "        return 0\n"
        "    fi\n"
        "\n"
        "    case \"$prev\" in\n"
        "        -f|--file|-o|--output)\n"
        "            COMPREPLY=( $(compgen -f -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --sanitize|--ops|--operations)\n"
        "            COMPREPLY=( $(compgen -W \"complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        -d|--descriptors|--descriptor)\n"
        "            local prefix=\"\" last=\"$cur\"\n"
        "            if [[ \"$cur\" == *,* ]]; then\n"
        "                prefix=\"${cur%,*},\"\n"
        "                last=\"${cur##*,}\"\n"
        "            fi\n"
        "            local descs=\"all $(cchem compute --list 2>/dev/null)\"\n"
        "            local matches=$(compgen -W \"$descs\" -- \"$last\")\n"
        "            COMPREPLY=()\n"
        "            local m\n"
        "            for m in $matches; do\n"
        "                COMPREPLY+=( \"${prefix}${m}\" )\n"
        "            done\n"
        "            return 0 ;;\n"
        "        --category)\n"
        "            COMPREPLY=( $(compgen -W \"counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        -t|--type)\n"
        "            COMPREPLY=( $(compgen -W \"morgan circular pharmacophore wave autocorr2d\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --metric)\n"
        "            COMPREPLY=( $(compgen -W \"tanimoto dice cosine l2\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --splitting-method|--method)\n"
        "            COMPREPLY=( $(compgen -W \"random scaffold\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --style)\n"
        "            COMPREPLY=( $(compgen -W \"wireframe sticks balls-sticks spacefill surface\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --mode)\n"
        "            COMPREPLY=( $(compgen -W \"2d 3d\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --line-cap)\n"
        "            COMPREPLY=( $(compgen -W \"round butt square\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --surface-color)\n"
        "            COMPREPLY=( $(compgen -W \"uniform atom polarity\" -- \"$cur\") )\n"
        "            return 0 ;;\n"
        "        --format)\n"
        "            if [[ \"$cmd\" == \"depict\" || \"$cmd\" == \"draw\" || \"$cmd\" == \"render\" ]]; then\n"
        "                COMPREPLY=( $(compgen -W \"png jpg svg\" -- \"$cur\") )\n"
        "            else\n"
        "                COMPREPLY=( $(compgen -W \"text json csv bitstring\" -- \"$cur\") )\n"
        "            fi\n"
        "            return 0 ;;\n"
        "    esac\n\n",

        "    case \"$cmd\" in\n"
        "        canonicalize|canon|c)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output -n --ncpu --threads --no-stereo -k --kekulize --sanitize --list-tautomers -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        validate|val|v)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -o --output --valid-only -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        sanitize|san|s)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output -n --ncpu --threads --ops --operations --unsalt --neutralize --aromatize --kekulize --normalize --remove-stereo --remove-isotopes --remove-h --validate -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        tautomers|taut)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -o --output --canonical --max -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        compare|cmp|eq)\n"
        "            COMPREPLY=( $(compgen -W \"--no-stereo -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        scaffold|scaf|murcko)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -c --outcol -o --output -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        compute|desc|d)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -d --descriptors -a --all -o --output -n --ncpu --threads --no-canonicalization -l --list --category --search -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        fingerprint|fp)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col -o --output -t --type -r --radius --channels --nbits --format -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        similarity|sim)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file -s --smiles-col --col --name-col -o --output -t --type -r --radius --channels --metric --binary --top --threshold -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        split|sp)\n"
        "            COMPREPLY=( $(compgen -W \"-f --file -o --output -s --smiles-col --col -r --split-ratios --ratios -m --splitting-method --method --stratified -n --ncpu --threads --seed -v --verbose -h --help\" -- \"$cur\") ) ;;\n"
        "        depict|draw|render)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles -f --file --smiles-col --col --name-col --delimiter --prefix --format --limit --offset -o --output -s --style -m --mode -W --width -H --height --margin --scale --bond-length --bond-width --heteroatom-gap --line-cap --show-carbons --show-hydrogens --terminal-carbons --font-scale --colored-atoms --atom-filling --proportional-atoms --no-proportional --surface-color --max-iter --toggle-aromaticity --transparent --transparent-background --quality -v --verbose --debug -h --help\" -- \"$cur\") ) ;;\n"
        "        info|i)\n"
        "            COMPREPLY=( $(compgen -W \"-S --smiles --json -h --help\" -- \"$cur\") ) ;;\n"
        "        completions|completion)\n"
        "            COMPREPLY=( $(compgen -W \"bash zsh fish powershell -h --help\" -- \"$cur\") ) ;;\n"
        "    esac\n"
        "}\n"
        "complete -F _cchem_completions cchem\n",
        NULL
    };
    print_chunks(chunks);
}

static void print_zsh_completions(void) {
    static const char* const chunks[] = {
        "#compdef cchem\n"
        "# Zsh completion for cchem\n"
        "# Enable with: eval \"$(cchem completions zsh)\"\n"
        "_cchem_descriptors() {\n"
        "    local -a descs\n"
        "    descs=(all ${(f)\"$(cchem compute --list 2>/dev/null)\"})\n"
        "    _values -s , 'descriptor' $descs\n"
        "}\n\n"
        "_cchem() {\n"
        "    local context state line\n"
        "    typeset -A opt_args\n\n"
        "    local -a commands\n"
        "    commands=(\n"
        "        'canonicalize:Canonicalize SMILES strings'\n"
        "        'validate:Validate SMILES syntax'\n"
        "        'sanitize:Sanitize and normalize SMILES strings'\n"
        "        'tautomers:Enumerate tautomers or compute canonical tautomer'\n"
        "        'compare:Check chemical equivalence of two SMILES'\n"
        "        'scaffold:Extract Bemis-Murcko scaffolds'\n"
        "        'compute:Compute 3,800+ molecular descriptors'\n"
        "        'fingerprint:Compute molecular fingerprints (Morgan, WaveFP, etc.)'\n"
        "        'similarity:Compute pairwise similarity or screen libraries'\n"
        "        'split:Split dataset into train/val/test sets'\n"
        "        'depict:Generate 2D/3D molecular structure images'\n"
        "        'info:Display physicochemical summary of a molecule'\n"
        "        'completions:Generate shell completion scripts'\n"
        "        'version:Show version information'\n"
        "        'help:Show help message'\n"
        "    )\n\n"
        "    _arguments -C \\\n"
        "        '(-h --help)'{-h,--help}'[Show help message]' \\\n"
        "        '(-V --version)'{-V,--version}'[Show version information]' \\\n"
        "        '1:command:->cmd' \\\n"
        "        '*::arg:->args'\n\n"
        "    case $state in\n"
        "        cmd)\n"
        "            _describe -t commands 'cchem command' commands\n"
        "            ;;\n"
        "        args)\n"
        "            case $words[1] in\n",

        "                canonicalize|canon|c)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[Single SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(csv|tsv|smi|smiles|parquet|pq)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-n --ncpu --threads)'{-n,--ncpu,--threads}'[Worker threads]:count:' \\\n"
        "                        '--no-stereo[Ignore stereochemistry]' \\\n"
        "                        '(-k --kekulize)'{-k,--kekulize}'[Output Kekule form]' \\\n"
        "                        '--sanitize[Sanitization operations]:ops:(complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate)' \\\n"
        "                        '--list-tautomers[List tautomers]' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                validate|val|v)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(smi|smiles|csv|tsv)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '--valid-only[Output only valid entries]' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n",

        "                sanitize|san|s)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(smi|smiles|csv|tsv|parquet|pq)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-n --ncpu --threads)'{-n,--ncpu,--threads}'[Worker threads]:count:' \\\n"
        "                        '(--ops --operations)'{--ops,--operations}'[Operations list]:ops:(complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate)' \\\n"
        "                        '--unsalt[Remove salts]' '--neutralize[Neutralize charges]' \\\n"
        "                        '--aromatize[Aromatize rings]' '--kekulize[Kekulize rings]' \\\n"
        "                        '--normalize[Normalize functional groups]' '--remove-stereo[Remove stereochemistry]' \\\n"
        "                        '--remove-isotopes[Remove isotopes]' '--remove-h[Remove explicit H]' \\\n"
        "                        '--validate[Validate structure]' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                tautomers|taut)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(smi|smiles|csv|tsv)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '--canonical[Canonical tautomer only]' \\\n"
        "                        '--max[Max tautomers]:count:' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                compare|cmp|eq)\n"
        "                    _arguments \\\n"
        "                        '--no-stereo[Ignore stereochemistry]' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' \\\n"
        "                        '1:smiles1:' '2:smiles2:' ;;\n",

        "                scaffold|scaf|murcko)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(smi|smiles|csv|tsv)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-c --outcol)'{-c,--outcol}'[Output column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                compute|desc|d)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(csv|tsv|smi|smiles|parquet|pq)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-d --descriptors --descriptor)'{-d,--descriptors,--descriptor}'[Descriptor list]:descriptors:_cchem_descriptors' \\\n"
        "                        '(-a --all)'{-a,--all}'[Compute all descriptors]' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-n --ncpu --threads)'{-n,--ncpu,--threads}'[Worker threads]:count:' \\\n"
        "                        '--no-canonicalization[Skip canonicalization]' \\\n"
        "                        '(-l --list)'{-l,--list}'[List available descriptors]' \\\n"
        "                        '--category[Filter by category]:category:(counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional)' \\\n"
        "                        '--search[Search descriptor names]:pattern:' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n",

        "                fingerprint|fp)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file]:file:_files -g \"*.(smi|smiles|csv|tsv)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-t --type)'{-t,--type}'[Fingerprint type]:type:(morgan circular pharmacophore wave autocorr2d)' \\\n"
        "                        '(-r --radius)'{-r,--radius}'[Radius]:radius:' \\\n"
        "                        '--channels[WaveFP channels]:channels:(64 128 192 256)' \\\n"
        "                        '--nbits[Fold to N bits]:nbits:(512 1024 2048 4096)' \\\n"
        "                        '--format[Output format]:format:(text json csv bitstring)' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                similarity|sim)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[Query SMILES]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Library file]:file:_files -g \"*.(smi|smiles|csv|tsv)\"' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '--name-col[Name column]:column:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file]:file:_files' \\\n"
        "                        '(-t --type)'{-t,--type}'[Fingerprint type]:type:(morgan circular pharmacophore wave autocorr2d)' \\\n"
        "                        '(-r --radius)'{-r,--radius}'[Radius]:radius:' \\\n"
        "                        '--channels[WaveFP channels]:channels:(64 128 192 256)' \\\n"
        "                        '--metric[Similarity metric]:metric:(tanimoto dice cosine l2)' \\\n"
        "                        '--binary[Binary mode]' '--top[Top K hits]:k:' '--threshold[Min threshold]:t:' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                split|sp)\n"
        "                    _arguments \\\n"
        "                        '(-f --file)'{-f,--file}'[Input CSV/TSV file]:file:_files -g \"*.(csv|tsv)\"' \\\n"
        "                        '(-o --output)'{-o,--output}'[Comma-separated output files]:files:' \\\n"
        "                        '(-s --smiles-col --col)'{-s,--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '(-r --split-ratios --ratios)'{-r,--split-ratios,--ratios}'[Split ratios]:ratios:' \\\n"
        "                        '(-m --splitting-method --method)'{-m,--splitting-method,--method}'[Method]:method:(random scaffold)' \\\n"
        "                        '--stratified[Stratified scaffold split]' \\\n"
        "                        '(-n --ncpu --threads)'{-n,--ncpu,--threads}'[Worker threads]:count:' \\\n"
        "                        '--seed[Random seed]:seed:' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n",

        "                depict|draw|render)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[Single SMILES]:smiles:' \\\n"
        "                        '(-f --file)'{-f,--file}'[Input file (CSV/TSV/SMI)]:file:_files -g \"*.(csv|tsv|smi|smiles|txt)\"' \\\n"
        "                        '(--smiles-col --col)'{--smiles-col,--col}'[SMILES column name]:column:' \\\n"
        "                        '--name-col[Name/ID column]:column:' \\\n"
        "                        '--delimiter[Field delimiter]:delim:' \\\n"
        "                        '--prefix[Filename prefix]:prefix:' \\\n"
        "                        '--format[Batch image format]:format:(png jpg svg)' \\\n"
        "                        '--limit[Max molecules]:n:' '--offset[Skip rows]:n:' \\\n"
        "                        '(-o --output)'{-o,--output}'[Output file or directory]:path:_files' \\\n"
        "                        '(-s --style)'{-s,--style}'[Render style]:style:(wireframe sticks balls-sticks spacefill surface)' \\\n"
        "                        '(-m --mode)'{-m,--mode}'[Depiction mode]:mode:(2d 3d)' \\\n"
        "                        '(-W --width)'{-W,--width}'[Width in px]:px:' \\\n"
        "                        '(-H --height)'{-H,--height}'[Height in px]:px:' \\\n"
        "                        '--margin[Margin in px]:px:' '--scale[Resolution scale]:factor:' \\\n"
        "                        '--bond-length[Bond length]:px:' '--bond-width[Bond width]:px:' \\\n"
        "                        '--heteroatom-gap[Heteroatom gap]:gap:' \\\n"
        "                        '--line-cap[Line cap]:cap:(round butt square)' \\\n"
        "                        '--show-carbons[Show carbon labels]' '--show-hydrogens[Show hydrogens]' \\\n"
        "                        '--terminal-carbons[Show terminal CH3]' '--font-scale[Font scale]:scale:' \\\n"
        "                        '--colored-atoms[Colored atom labels]' '--atom-filling[Filled CPK spheres]' \\\n"
        "                        '--proportional-atoms[Scale by VDW]' '--no-proportional[Disable proportional]' \\\n"
        "                        '--surface-color[Surface coloring]:mode:(uniform atom polarity)' \\\n"
        "                        '--max-iter[3D optimization iterations]:iter:' \\\n"
        "                        '--toggle-aromaticity[Draw aromatic circles]' \\\n"
        "                        '(--transparent --transparent-background)'{--transparent,--transparent-background}'[Transparent background]' \\\n"
        "                        '--quality[JPEG quality]:q:' \\\n"
        "                        '(-v --verbose)'{-v,--verbose}'[Verbose output]' '--debug[Debug output]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                info|i)\n"
        "                    _arguments \\\n"
        "                        '(-S --smiles)'{-S,--smiles}'[SMILES string]:smiles:' \\\n"
        "                        '--json[Output JSON]' \\\n"
        "                        '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "                completions|completion)\n"
        "                    _arguments '1:shell:(bash zsh fish powershell)' '(-h --help)'{-h,--help}'[Show help]' ;;\n"
        "            esac\n"
        "            ;;\n"
        "    esac\n"
        "}\n\n"
        "if [ \"$funcstack[1]\" = \"_cchem\" ]; then\n"
        "    _cchem \"$@\"\n"
        "else\n"
        "    compdef _cchem cchem\n"
        "fi\n",
        NULL
    };
    print_chunks(chunks);
}

static void print_fish_completions(void) {
    static const char* const chunks[] = {
        "# Fish completion for cchem\n"
        "# Enable with: cchem completions fish | source\n"
        "set -l cchem_cmds canonicalize canon c validate val v sanitize san s tautomers taut compare cmp eq scaffold scaf murcko compute desc d fingerprint fp similarity sim split sp depict draw render info i completions completion version help\n\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a canonicalize -d 'Canonicalize SMILES strings'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a validate -d 'Validate SMILES syntax'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a sanitize -d 'Sanitize and normalize SMILES'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a tautomers -d 'Enumerate tautomers'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a compare -d 'Compare two SMILES strings'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a scaffold -d 'Extract Bemis-Murcko scaffolds'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a compute -d 'Compute molecular descriptors'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a fingerprint -d 'Compute molecular fingerprints'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a similarity -d 'Compute molecular similarity'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a split -d 'Split dataset (random/scaffold)'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a depict -d 'Generate 2D/3D structure images'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a info -d 'Molecule physicochemical summary'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a completions -d 'Generate shell completions'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a version -d 'Show version'\n"
        "complete -c cchem -f -n \"not __fish_seen_subcommand_from $cchem_cmds\" -a help -d 'Show help'\n\n",

        "# canonicalize\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s S -l smiles -r -d 'Single SMILES'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s c -l outcol -r -d 'Output column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s o -l output -r -F -d 'Output file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s n -l ncpu -r -d 'Worker threads'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -l no-stereo -d 'Ignore stereochemistry'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -s k -l kekulize -d 'Kekule output'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -l sanitize -r -f -a 'complete unsalt aromatize kekulize neutralize normalize remove-stereo remove-isotopes remove-h validate' -d 'Sanitize options'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from canonicalize canon c' -l list-tautomers -d 'List tautomers'\n\n"
        "# validate\n"
        "complete -c cchem -n '__fish_seen_subcommand_from validate val v' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from validate val v' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from validate val v' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from validate val v' -s o -l output -r -F -d 'Output file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from validate val v' -l valid-only -d 'Only valid entries'\n\n"
        "# sanitize\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -s o -l output -r -F -d 'Output file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l unsalt -d 'Remove salts'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l neutralize -d 'Neutralize charges'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l aromatize -d 'Aromatize rings'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l kekulize -d 'Kekulize rings'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l normalize -d 'Normalize functional groups'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l remove-stereo -d 'Remove stereochemistry'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l remove-isotopes -d 'Remove isotopes'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from sanitize san s' -l remove-h -d 'Remove explicit H'\n\n",

        "# tautomers & scaffold\n"
        "complete -c cchem -n '__fish_seen_subcommand_from tautomers taut' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from tautomers taut' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from tautomers taut' -l canonical -d 'Canonical tautomer only'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from tautomers taut' -l max -r -d 'Maximum tautomers'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from scaffold scaf murcko' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from scaffold scaf murcko' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from scaffold scaf murcko' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from scaffold scaf murcko' -s o -l output -r -F -d 'Output file'\n\n"
        "# compute\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s d -l descriptors -r -f -a 'all (cchem compute --list 2>/dev/null)' -d 'Descriptors'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s a -l all -d 'Compute all descriptors'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s l -l list -d 'List descriptors'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -l category -r -f -a 'counts ratios properties electronic steric energetic bitstring fingerprint custom constitutional' -d 'Filter category'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from compute desc d' -s o -l output -r -F -d 'Output file'\n\n",

        "# fingerprint & similarity\n"
        "complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp similarity sim' -s S -l smiles -r -d 'SMILES string'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp similarity sim' -s f -l file -r -F -d 'Input file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp similarity sim' -s t -l type -r -f -a 'morgan circular pharmacophore wave autocorr2d' -d 'Fingerprint type'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp similarity sim' -s r -l radius -r -d 'Radius'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from fingerprint fp' -l format -r -f -a 'text json csv bitstring' -d 'Output format'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from similarity sim' -l metric -r -f -a 'tanimoto dice cosine l2' -d 'Similarity metric'\n\n"
        "# split\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -s f -l file -r -F -d 'Input CSV/TSV'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -s o -l output -r -d 'Output files'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -s s -l smiles-col -r -d 'SMILES column'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -s r -l split-ratios -r -d 'Split ratios'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -s m -l splitting-method -r -f -a 'random scaffold' -d 'Splitting method'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -l stratified -d 'Stratified scaffold split'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from split sp' -l seed -r -d 'Random seed'\n\n"
        "# depict\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s S -l smiles -r -d 'Single SMILES'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s f -l file -r -F -d 'Input CSV/TSV/SMI file'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l smiles-col -r -d 'SMILES column name'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l name-col -r -d 'Name/ID column name'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l format -r -f -a 'png jpg svg' -d 'Batch image format'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s o -l output -r -F -d 'Output file or directory'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s s -l style -r -f -a 'wireframe sticks balls-sticks spacefill surface' -d 'Render style'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -s m -l mode -r -f -a '2d 3d' -d 'Depiction mode'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l line-cap -r -f -a 'round butt square' -d 'Line cap'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l surface-color -r -f -a 'uniform atom polarity' -d 'Surface color'\n"
        "complete -c cchem -n '__fish_seen_subcommand_from depict draw render' -l transparent -d 'Transparent background'\n\n"
        "# completions\n"
        "complete -c cchem -f -n '__fish_seen_subcommand_from completions completion' -a 'bash zsh fish powershell' -d 'Shell'\n",
        NULL
    };
    print_chunks(chunks);
}

static void print_powershell_completions(void) {
    fputs(
        "# PowerShell completion for cchem\n"
        "# Enable with: cchem completions powershell | Out-String | Invoke-Expression\n"
        "Register-ArgumentCompleter -Native -CommandName cchem -ScriptBlock {\n"
        "    param($wordToComplete, $commandAst, $cursorPosition)\n"
        "    $tokens = $commandAst.CommandElements | ForEach-Object { $_.Extent.Text }\n"
        "    $commands = @('canonicalize','validate','sanitize','tautomers','compare','scaffold','compute','fingerprint','similarity','split','depict','info','completions','version','help')\n"
        "    if ($tokens.Count -le 2 -and ($tokens.Count -lt 2 -or $tokens[1] -eq $wordToComplete)) {\n"
        "        $commands | Where-Object { $_ -like \"$wordToComplete*\" } | ForEach-Object {\n"
        "            [System.Management.Automation.CompletionResult]::new($_, $_, 'ParameterValue', $_)\n"
        "        }\n"
        "        return\n"
        "    }\n"
        "    $sub = $tokens[1]\n"
        "    $opts = switch ($sub) {\n"
        "        'canonicalize' { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','-n','--ncpu','--no-stereo','-k','--kekulize','--sanitize','--list-tautomers','-v','--verbose','-h','--help') }\n"
        "        'validate'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','--valid-only','-v','--verbose','-h','--help') }\n"
        "        'sanitize'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','--ops','--unsalt','--neutralize','--aromatize','--kekulize','--normalize','--remove-stereo','--remove-isotopes','--remove-h','--validate','-v','--verbose','-h','--help') }\n"
        "        'tautomers'    { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','--canonical','--max','-v','--verbose','-h','--help') }\n"
        "        'compare'      { @('--no-stereo','-v','--verbose','-h','--help') }\n"
        "        'scaffold'     { @('-S','--smiles','-f','--file','-s','--smiles-col','-c','--outcol','-o','--output','-v','--verbose','-h','--help') }\n"
        "        'compute'      { @('-S','--smiles','-f','--file','-s','--smiles-col','-d','--descriptors','-a','--all','-o','--output','-n','--ncpu','--no-canonicalization','-l','--list','--category','--search','-v','--verbose','-h','--help') }\n"
        "        'fingerprint'  { @('-S','--smiles','-f','--file','-s','--smiles-col','-o','--output','-t','--type','-r','--radius','--channels','--nbits','--format','-v','--verbose','-h','--help') }\n"
        "        'similarity'   { @('-S','--smiles','-f','--file','-s','--smiles-col','--name-col','-o','--output','-t','--type','-r','--radius','--channels','--metric','--binary','--top','--threshold','-v','--verbose','-h','--help') }\n"
        "        'split'        { @('-f','--file','-o','--output','-s','--smiles-col','-r','--split-ratios','-m','--splitting-method','--stratified','-n','--ncpu','--seed','-v','--verbose','-h','--help') }\n"
        "        'depict'       { @('-S','--smiles','-f','--file','--smiles-col','--name-col','--delimiter','--prefix','--format','--limit','--offset','-o','--output','-s','--style','-m','--mode','-W','--width','-H','--height','--margin','--scale','--transparent','-v','--verbose','-h','--help') }\n"
        "        'info'         { @('-S','--smiles','--json','-h','--help') }\n"
        "        'completions'  { @('bash','zsh','fish','powershell') }\n"
        "        default        { @('-h','--help') }\n"
        "    }\n"
        "    $opts | Where-Object { $_ -like \"$wordToComplete*\" } | ForEach-Object {\n"
        "        [System.Management.Automation.CompletionResult]::new($_, $_, 'ParameterValue', $_)\n"
        "    }\n"
        "}\n",
        stdout);
}

int cmd_completions(int argc, char* argv[]) {
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_completions_usage(argv[0]);
            return 0;
        }
    }

    if (argc < 2) {
        cli_print_error("Shell name required (bash, zsh, fish, powershell)");
        print_completions_usage(argv[0]);
        return 1;
    }

    const char* shell = argv[1];
    if (strcasecmp(shell, "bash") == 0) {
        print_bash_completions();
        return 0;
    } else if (strcasecmp(shell, "zsh") == 0) {
        print_zsh_completions();
        return 0;
    } else if (strcasecmp(shell, "fish") == 0) {
        print_fish_completions();
        return 0;
    } else if (strcasecmp(shell, "powershell") == 0 || strcasecmp(shell, "pwsh") == 0) {
        print_powershell_completions();
        return 0;
    }

    cli_print_error("Unsupported shell '%s'. Supported: bash, zsh, fish, powershell", shell);
    return 1;
}
