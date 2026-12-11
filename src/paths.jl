# Repository root and its data/ and figures/ folders, the same from every file (scripts sit one or two folders down)
const QUARTETS_ROOT = dirname(@__DIR__)
figpath(name) = joinpath(QUARTETS_ROOT, "figures", name)
datapath(name) = joinpath(QUARTETS_ROOT, "data", name)
