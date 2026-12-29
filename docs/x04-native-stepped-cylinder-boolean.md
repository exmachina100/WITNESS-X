# Native nonshared-height coaxial cylindrical Union and Intersection

The exact rational cylindrical native operand profile now admits
genuine Union and Intersection for a distinct nonshared-height
coaxial configuration. The strictly larger-radius cylinder begins
below the smaller-radius cylinder; the smaller cylinder begins
strictly within the larger cylinder's Z range and ends strictly
above it. The axis must coincide exactly, radial and axial margins
must be positive, and the native smaller cylinder height section
parameter must be exactly representable. Other overlap orders,
touching, equal radius, noncoaxial, and Difference requests refuse
in this profile.

Union is the larger cylinder over its original full height and the
smaller original cylinder over its exact upper native trim band.
The original larger upper cap plane is retrimmed to a true annular
shoulder, with its original outer circle and the smaller original
cylindrical intersection circle as its inner ring. The two end disks
remain original faces. The native ring-aware circular sewing profile
admits one or two exact circular annular planar faces; the existing
separate rectangular-hole profile is unchanged. The actual union
shell is 11 faces, 24 edges, 16 vertices, Euler characteristic 2,
genus 0.

Intersection is the original smaller cylinder over its exact lower
native trim band; its bottom disk is unchanged, and its upper disk
is a new exact circular trim on the original larger upper cap plane.
The actual intersection shell is 6 faces, 12 edges, 8 vertices,
Euler characteristic 2, genus 0.

Neither operation rebuilds the original cylindrical side surfaces,
and the new closed section is the actual original rational cylinder
lift paired to the original source cap plane. The native sewer
verifies original trim edge lift agreement, opposite face senses,
vertex links and connected orientable topology. Original source
face and unchanged/trimmed edge identities are explicit, with
original vertical edge height fractions preserved. The newly
constructed section edges and vertices are not falsely identified as
original source edges or vertices.

The strict overlap proof gives an independent positive enclosure
volume. Union is pi times (R² large height + r² upper extension);
intersection is pi times r² overlap height. Both use outward
binary64 bounds. This is a real bounded curved Boolean family with
different lower/upper source support topology, not a graph-height
slab, arbitrary intersection claim, or full app usability.
