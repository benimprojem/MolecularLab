"""Dependency-free SVG plots for band structures and DOS domain records."""
from __future__ import annotations
from html import escape
from math import isfinite
from molecular_lab.materials.electronic_structure import BandStructureData, DensityOfStatesData, ProjectedDensityOfStatesData

PALETTE=("#2563eb","#dc2626","#059669","#9333ea","#d97706")

def _validate_size(width,height):
    if isinstance(width,bool) or isinstance(height,bool) or width<480 or height<320:
        raise ValueError("SVG dimensions must be at least 480x320 pixels")

def _start(width,height,title):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',f'<title>{escape(title)}</title>','<rect width="100%" height="100%" fill="white"/>',f'<text x="{width/2}" y="30" text-anchor="middle" font-size="20" font-family="sans-serif">{escape(title)}</text>']

def _axes(out,width,height,left,right,top,bottom,xlabel,ylabel,low,high):
    for i in range(6):
        v=low+(high-low)*i/5
        y=bottom-(v-low)/(high-low)*(bottom-top)
        out.append(f'<line x1="{left}" y1="{y:.2f}" x2="{right}" y2="{y:.2f}" stroke="#e5e7eb"/>')
        out.append(f'<text x="{left-8}" y="{y+4:.2f}" text-anchor="end" font-size="11">{v:.3g}</text>')
    out.extend([f'<line x1="{left}" y1="{top}" x2="{left}" y2="{bottom}" stroke="#111827"/>',f'<line x1="{left}" y1="{bottom}" x2="{right}" y2="{bottom}" stroke="#111827"/>',f'<text x="{(left+right)/2}" y="{height-18}" text-anchor="middle" font-size="13">{escape(xlabel)}</text>',f'<text x="18" y="{(top+bottom)/2}" text-anchor="middle" transform="rotate(-90 18 {(top+bottom)/2})" font-size="13">{escape(ylabel)}</text>'])

def render_band_structure_svg(data:BandStructureData,*,width=1000,height=650,energy_range_ev=None,title="Band structure"):
    _validate_size(width,height)
    vals=[v for ch in data.channels for band in ch.energies_ev for v in band]
    if not vals: raise ValueError("band structure contains no energies")
    low,high=energy_range_ev or (min(vals),max(vals))
    if not isfinite(low) or not isfinite(high) or high<=low: raise ValueError("energy range must be finite and increasing")
    if high-low<1e-9: low,high=low-1,high+1
    left,right,top,bottom=72.,width-28.,58.,height-65.
    xmax=max(1,len(data.kpoints)-1)
    out=_start(width,height,title);_axes(out,width,height,left,right,top,bottom,"Sampled k-point index","Energy (eV)",low,high)
    if data.fermi_level_ev is not None and low<=data.fermi_level_ev<=high:
        y=bottom-(data.fermi_level_ev-low)/(high-low)*(bottom-top)
        out.append(f'<line x1="{left}" y1="{y:.2f}" x2="{right}" y2="{y:.2f}" stroke="#dc2626" stroke-dasharray="5 4"/>')
    for ci,ch in enumerate(data.channels):
        color=PALETTE[ci%len(PALETTE)]
        for bi,band in enumerate(ch.energies_ev,1):
            pts=[]
            for k,e in enumerate(band):
                x=left+k/xmax*(right-left);y=bottom-(e-low)/(high-low)*(bottom-top);pts.append(f"{x:.2f},{y:.2f}")
            out.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{color}" stroke-width="1.5"><title>{escape(ch.spin_channel)} band {bi}</title></polyline>')
    out.append("</svg>");return "\n".join(out)

def _dos_svg(energies,curves,fermi,*,width,height,title):
    _validate_size(width,height);curves=tuple(curves)
    if len(energies)<2 or not curves: raise ValueError("DOS plot requires energy grid and curves")
    if any(len(y)!=len(energies) for _,y in curves): raise ValueError("DOS curve lengths must match energy grid")
    if any(not isfinite(e) for e in energies): raise ValueError("energy values must be finite")
    low,high=min(energies),max(energies)
    if high<=low: raise ValueError("energy grid must span a nonzero range")
    maxdos=max((v for _,curve in curves for v in curve),default=0.)
    if not isfinite(maxdos) or maxdos<=0:maxdos=1.
    left,right,top,bottom=80.,width-230.,58.,height-65.
    out=_start(width,height,title);_axes(out,width,height,left,right,top,bottom,"Density of states (states/eV)","Energy (eV)",low,high)
    if fermi is not None and low<=fermi<=high:
        y=bottom-(fermi-low)/(high-low)*(bottom-top);out.append(f'<line x1="{left}" y1="{y:.2f}" x2="{right}" y2="{y:.2f}" stroke="#dc2626" stroke-dasharray="5 4"/>')
    for i,(label,curve) in enumerate(curves):
        pts=[]
        for dos,e in zip(curve,energies):
            x=left+dos/maxdos*(right-left);y=bottom-(e-low)/(high-low)*(bottom-top);pts.append(f"{x:.2f},{y:.2f}")
        color=PALETTE[i%len(PALETTE)]
        out.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{color}" stroke-width="1.6"><title>{escape(label)}</title></polyline>')
        out.append(f'<text x="{right+12}" y="{top+16+i*17}" font-size="10" fill="{color}">{escape(label)}</text>')
    out.append("</svg>");return "\n".join(out)

def render_density_of_states_svg(data:DensityOfStatesData,*,width=1000,height=650,title="Density of states"):
    return _dos_svg(data.energies_ev,((c.spin_channel,c.density_states_per_ev) for c in data.channels),data.fermi_level_ev,width=width,height=height,title=title)

def render_projected_dos_svg(data:ProjectedDensityOfStatesData,*,width=1000,height=650,title="Projected density of states"):
    curves=((f"{r.element}{r.atom_index} · {r.spin_channel} · wfc {r.wavefunction_index} (l={r.angular_momentum})",r.local_dos_states_per_ev) for r in data.records)
    return _dos_svg(data.energies_ev,curves,data.fermi_level_ev,width=width,height=height,title=title)
