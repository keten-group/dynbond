/* -*- c++ -*- ----------------------------------------------------------
   fix bond/kinetic: the energy of ONE angle, dihedral or improper term
   at the current coordinates.

   Angle has single().  Dihedral and Improper do not, so the style's own
   compute() is called on a one-entry list.  Everything that call can
   touch is saved and restored exactly:
     force->newton_bond                (forced to 1 so ev_tally books the
                                        whole term on this rank)
     neighbor->dihedrallist / ndihedrallist   (or improperlist / nimproperlist)
     style->energy, style->virial[6]  (public accumulators)
     atom->f of the four list atoms   (the only atoms compute() writes)
   Not restorable from outside, and read by nothing between this call and
   the next compute(), which re-derives them from its arguments: the
   protected flags evflag, eflag_*, vflag_*, cvflag_atom.  With eflag =
   ENERGY_GLOBAL and vflag = 0, ev_setup() neither grows nor zeroes eatom,
   vatom or cvatom.
------------------------------------------------------------------------- */

#ifndef LMP_DYNBOND_TERM_ENERGY_H
#define LMP_DYNBOND_TERM_ENERGY_H

#include "angle.h"
#include "atom.h"
#include "dihedral.h"
#include "force.h"
#include "improper.h"
#include "neighbor.h"

namespace LAMMPS_NS {
namespace TermEnergy {

  inline double angle(Force *force, int type, int i1, int i2, int i3)
  {
    return force->angle->single(type, i1, i2, i3);
  }

  template <class Style>
  inline double four_body(Atom *atom, Force *force, Neighbor *neighbor, Style *style,
                          int **&listptr, int &nlist, int type, int i1, int i2, int i3,
                          int i4)
  {
    double **f = atom->f;
    const int idx[4] = {i1, i2, i3, i4};
    double fsave[4][3];
    for (int a = 0; a < 4; a++)
      for (int k = 0; k < 3; k++) fsave[a][k] = f[idx[a]][k];
    const double esave = style->energy;
    double vsave[6];
    for (int k = 0; k < 6; k++) vsave[k] = style->virial[k];
    int **const lsave = listptr;
    const int nsave = nlist;
    const int newton_save = force->newton_bond;

    int row[5] = {i1, i2, i3, i4, type};
    int *rowp = row;
    listptr = &rowp;
    nlist = 1;
    force->newton_bond = 1;
    style->compute(ENERGY_GLOBAL, 0);
    const double e = style->energy;

    force->newton_bond = newton_save;
    listptr = lsave;
    nlist = nsave;
    for (int k = 0; k < 6; k++) style->virial[k] = vsave[k];
    style->energy = esave;
    for (int a = 0; a < 4; a++)
      for (int k = 0; k < 3; k++) f[idx[a]][k] = fsave[a][k];
    return e;
  }

  inline double dihedral(Atom *atom, Force *force, Neighbor *neighbor, int type, int i1,
                         int i2, int i3, int i4)
  {
    return four_body(atom, force, neighbor, force->dihedral, neighbor->dihedrallist,
                     neighbor->ndihedrallist, type, i1, i2, i3, i4);
  }

  inline double improper(Atom *atom, Force *force, Neighbor *neighbor, int type, int i1,
                         int i2, int i3, int i4)
  {
    return four_body(atom, force, neighbor, force->improper, neighbor->improperlist,
                     neighbor->nimproperlist, type, i1, i2, i3, i4);
  }

}    // namespace TermEnergy
}    // namespace LAMMPS_NS

#endif
