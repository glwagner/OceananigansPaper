using CairoMakie
fontfile(name) = joinpath(@__DIR__, "fonts", name * ".otf")
stix = (regular=fontfile("STIXTwoText-Regular"), bold=fontfile("STIXTwoText-Bold"), italic=fontfile("STIXTwoText-Italic"), bold_italic=fontfile("STIXTwoText-BoldItalic"))
mathfont = fontfile("STIXTwoMath-Regular")
MTE = CairoMakie.Makie.MathTeXEngine
MTE._default_fonts[:math] = mathfont
MTE.set_texfont_family!(MTE.FontFamily(Dict(:regular=>stix.regular, :bold=>stix.bold, :italic=>stix.italic, :bolditalic=>stix.bold_italic, :math=>mathfont)))


const TEXTWIDTH_BP = (387 * 72 / 72.27)
const APPENDIX_DIFFUSION_BP = 0.9 * (387 * 72 / 72.27)      # 356.4 bp
const BODY_PT_BP = (8 * 72 / 72.27)                      # 8 TeX pt in PostScript points

paper_fontsize(W; target_bp = TEXTWIDTH_BP) = BODY_PT_BP * W / target_bp

"""
    set_paper_theme!(W; target_bp = TEXTWIDTH_BP, extra...)

Set the STIX Two text and math theme with every text element at the body size
for a figure that is `W` units wide and printed `target_bp` points wide. Pass any extra theme attributes in `extra`.
"""
function set_paper_theme!(W; target_bp = TEXTWIDTH_BP, extra...)
    fs = paper_fontsize(W; target_bp)
    # Line widths and paddings scale with the figure width as well, so the printed figure looks like a figure
    # designed at 396 bp: 1 bp ≈ W / target_bp units.
    u = W / target_bp
    th = merge(Theme(fonts=stix, font=:regular),
               Theme(; fontsize = fs,
                     figure_padding = round(Int, 13.2u),   # ≈ 20 units at W = 600; room for end tick labels
                     Axis = (; xticksize = 3u, yticksize = 3u, spinewidth = 0.6u,
                               xtickwidth = 0.6u, ytickwidth = 0.6u, titlefont = :regular,
                               titlegap = 3u, xlabelpadding = 2u, ylabelpadding = 2u),
                     Colorbar = (; ticksize = 3u, tickwidth = 0.6u, spinewidth = 0.6u, size = 6u, labelpadding = 2u),
                     Legend = (; framevisible = false, patchsize = (12u, 8u), padding = (2u, 2u, 2u, 2u)),
                     extra...))
    set_theme!(th)
    @info "paper theme" W target_bp fontsize = fs
    return fs
end

"""
    save_paper(fig, name; target_bp = TEXTWIDTH_BP, dpi = 600, tight = true, widthtol = 0.005)

Tighten the canvas to the layout, check the width, and write `name.pdf` (exact printed size: pt_per_unit =
target_bp / W) and `name.png` (`dpi` at the printed size). Returns a NamedTuple for provenance.
"""
function save_paper(fig, name; target_bp = TEXTWIDTH_BP, dpi = 600, tight = true, widthtol = 0.005, W = nothing)
    W0 = W === nothing ? fig.scene.viewport[].widths[1] : W
    tight && resize_to_layout!(fig)
    Wf, Hf = fig.scene.viewport[].widths
    fs = to_value(fig.scene.theme.fontsize)
    eff = fs * target_bp / Wf
    abs(Wf - W0) / W0 > widthtol &&
        error("$name: tightened width $Wf ≠ design width $W0; printed font would be $(round(eff, digits = 3)) bp " *
              "(want $BODY_PT_BP). Make the layout width-determined.")
    pt = target_bp / Wf
    save(name * ".pdf", fig; pt_per_unit = pt)
    px = dpi * target_bp / 72 / Wf
    save(name * ".png", fig; px_per_unit = px)
    out = (; name, width_units = Wf, height_units = Hf, printed_width_bp = target_bp,
           printed_height_bp = Hf * pt, font_bp = eff, png_px = (round(Int, Wf * px), round(Int, Hf * px)))
    @info "saved" out...
    return out
end
