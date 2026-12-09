# ext/PlotsLabels.jl -- TeX-style labels rendered as maths
#
# The label strings built in `src/` ("log_{10}(|G_{13}^{eff}| / max|G_{13}^{eff}|)",
# "v_g [km/s]", "u_x (propag.dir.)", ...) are TeX, kept verbatim for MATLAB parity (MATLAB's
# text interpreter renders them) and compared in the core tests. Makie draws a plain `String`
# literally, so every label goes through `_texlabel` where the extension hands it to Makie:
# a string with TeX sub/superscripts becomes a `LaTeXString` (rendered by MathTeXEngine, no
# system LaTeX needed); any other string is returned unchanged.

using Makie: LaTeXString   # Makie's (from LaTeXStrings), defined but not exported; `L"..."` is

# a "word" (no spaces, brackets or commas; an opening "(" stays outside) containing a
# sub/superscript
const _TEXLBL_TOKEN = r"[^\s\[\](,]*[_^](?:\{[^}]*\}|[\p{L}\p{N}])[^\s\[\],]*"
const _TEXLBL_TOKEN_FULL = Regex("^(?:" * _TEXLBL_TOKEN.pattern * ")\$")
# the two forms scaleGreenData returns, written wholly in maths
const _TEXLBL_WHOLE = r"^(?:log_\{10\}\(.*\)|\|[^\s]*\|)$"
const _TEXLBL_OPS = ("/", "=", "+", "-")

"""
    _texlabel_math(s) -> String

The body of one maths span: `log`/`max`/`min`/`exp`/`ln` as upright function names, and
multi-letter sub/superscripts (`^{eff}`, `_norm`) upright (`\\mathrm`).
"""
function _texlabel_math(s::AbstractString)
    s = replace(s, r"(?<![\\A-Za-z])(log|max|min|exp|ln)(?![A-Za-z])" => s"\\\1")
    s = replace(s, r"([_^])\{([A-Za-z]{2,})\}" => s"\1{\\mathrm{\2}}")
    s = replace(s, r"([_^])([A-Za-z]{2,})" => s"\1{\\mathrm{\2}}")
    return s
end

"""
    _texlabel(s) -> Union{String,LaTeXString}

`s` as Makie should draw it. A string with TeX sub/superscripts becomes a `LaTeXString`: the
whole label in maths when it is one formula (the `scaleGreenData` forms, or only formula words
and `/ = + -`), otherwise each formula word in its own `\$…\$` with the text around it kept
("v_g [km/s]" -> "\$v_g\$ [km/s]"). A `LaTeXString` or a string without sub/superscripts is
returned unchanged.
"""
_texlabel(s::LaTeXString) = s
_texlabel(s) = s
function _texlabel(s::AbstractString)
    occursin(_TEXLBL_TOKEN, s) || return s
    pieces = split(s)
    if occursin(_TEXLBL_WHOLE, s) ||
       all(p -> occursin(_TEXLBL_TOKEN_FULL, p) || p in _TEXLBL_OPS, pieces)
        return LaTeXString("\$" * _texlabel_math(s) * "\$")
    end
    return LaTeXString(replace(s, _TEXLBL_TOKEN => t -> "\$" * _texlabel_math(t) * "\$"))
end
