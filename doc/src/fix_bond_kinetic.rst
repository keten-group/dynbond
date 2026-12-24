.. index:: fix bond/kinetic

fix bond/kinetic command
========================

.. note::

   DYNBOND version 0.1.2.  ``fix bond/kinetic`` belongs to the DYNBOND
   package.  It is not part of an official LAMMPS release.

.. _bk-syntax:

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID bond/kinetic Nevery rngseed seed temp tstyle tvalue keyword values ... channel values ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* bond/kinetic = style name of this fix command
* Nevery = process kinetic events every this many steps
* rngseed seed = seed for the counter-based random stream (positive integer)
* temp = temperature source for the rate law

  .. parsed-literal::

       *temp* values = *target* T or *protocol* pstyle pvalue or *ema* tau or *chunk* chunkID
         *target* T = use the constant thermostat setpoint T (temperature units)
         *protocol* *expr* "E" = prescribed uniform rate temperature T(t) from
           the expression E of the protocol time t (see below); must be positive
         *protocol* *table* file = the same, read from a one-dimensional table
           with *axis* *t* and *ordinate* *temperature*
         *ema* tau = per-atom exponential moving average of the kinetic
           temperature with time constant tau (time units)
         *chunk* chunkID = per-chunk kinetic temperature from the
           :doc:`compute chunk/atom <compute_chunk_atom>` with this ID

* zero or more global keyword/value pairs may be appended before the first channel block
* global keyword = *mode* or *accept* or *mtemp* or *termmix* or *termtype* or *unit* or *director* or *solver* or *press* or *elog* or *rxlog* or *statevar* or *ratecap* or *maxevents* or *residence* or *g0* or *gb* or *gcount* or *nu* or *eqdump*

  .. parsed-literal::

       *mode* value = *gate* or *metropolis* or *direct* or *equilibrium*
         *gate* = events allowed only inside the gate shell, where the bonded
           potential must equal the pairwise potential (default)
         *metropolis* = events proposed inside rc and accepted with
           min[1, exp(-dU/kB T)]
         *direct* = the supplied rate IS the final event rate: no acceptance
           factor and no second decision.  Uses the ungated off support of
           *metropolis* mode and keeps every on/exch selector
         *equilibrium* = every event rate is DERIVED from one free-energy target
           rather than supplied.  Requires *nu* and *g0* (or *gb* per managed
           bond type), and the rules carry no rate of their own.  Restricted
           domain; see below
       *g0* value = G
         G = free-energy offset of the single managed bond type (energy
           units).  Negative favours bonding.  Meaningful only in *mode*
           *equilibrium* with one managed bond type
       *gb* values = B G
         B = managed bond type, G = its free-energy offset (energy units).
           With two managed bond types every type needs a *gb*; *g0* and *gb*
           together, or *gb* for a type no rule manages, are errors
       *gcount* values = T d1 ... dm
         T = atom type, one end of the *on* rule.  dk = free-energy offset
           (energy units) the k-th managed bond of an atom of type T adds,
           on top of the offset of its bond type.  m = the *on* cap of that
           end, which must be finite.  At most once per type.  Meaningful
           only in *mode* *equilibrium*, see
           :ref:`Offsets that depend on the bond count <bk-gcount>`
       *nu* value = NU
         NU = common attempt scale of every derived event rate (inverse time
           units, positive).  Required by *mode* *equilibrium* and refused in
           every other mode.  It is NOT a promise that any accepted event rate
           equals NU: only the downhill direction of a pair is drawn at NU
       *eqdump* value = filename
         filename = write every eligible event of every ssa enumeration, with
           its accepted event rate, for the offline detailed-balance diagnostic.
           Serial runs only
       *press* value = P or *expr* "E" or *table* file
         P = constant prescribed pressure control value (pressure units)
         *expr* "E" = prescribed p(t) from the expression E
         *table* file = the same from a table with *axis* *t* and *ordinate*
           *pressure*.  This is a supplied control read by rate sources only.
           It is not a barostat and it is not an inferred local stress
       *solver* value = *subcycle* or *ssa*
         *subcycle* = first-reaction proposal clocks on a subdivided window
           (default)
         *ssa* = reference continuous-time solver: every eligible event
           carries its accepted event rate h = k*a, the waiting time is
           exponential with sum h, and the event is chosen with probability
           h/sum h.  Exact for the specified reaction process at frozen
           positions, rate temperatures and external state; see the
           restrictions below
       *elog* value = filename
         filename = write one line per executed event to this file
       *rxlog* value = filename
         filename = versioned reaction log with rule and pathway identity,
           event rates in linear and log form, and per-window per-pathway
           exposure integrals.  Independent of *elog*
       *maxevents* value = N
         N = abort if one window executes more than N events (default
           10000000).  A guard against a runaway model; it never clips a
           rate or truncates a window silently
       *residence* value = *yes* or *no*
         *yes* = keep the residence diagnostic per rule and warn when the
           window is not short against it (default)
         *no* = do none of it: no list, no summary line, no warning
       *statevar* value = name
         name = custom integer per-atom vector (e.g. i_flag) created by
           :doc:`fix property/atom <fix_property_atom>` with *ghost* *yes*,
           settable via the :doc:`set <set>` command, used by *state* keywords
       *accept* value = *full* or *bond*
         *full* = the Metropolis dU is the whole change of the event: the
           bond terms, the 1-2 pair switch, and with *newtype* or declared
           terms their energy (default)
         *bond* = the bond terms of the bonds made and broken alone.  A
           reproduction option for *mode* *metropolis*, refused in every
           other mode, with *newtype*, and with a declared angle, dihedral
           or improper type.  See :ref:`below <bk-r>`
       *mtemp* value = ID
         ID = a *compute temp* (any style whose name begins with temp) whose
           scalar, read once per window at its start, is the temperature of
           the Metropolis acceptance.  A reproduction option for *mode*
           *metropolis*.  See :ref:`below <bk-r>`
       *termmix* values = KIND T b1 b2 [b3] (may repeat)
         KIND = *angle*, *dihedral* or *improper*
         T = the type of a term of KIND whose managed bond types are the set
           {b1, b2[, b3]} and declare different types (two bond types for an
           angle, two or three for a dihedral or an improper).  See
           :ref:`Angle, dihedral and improper terms <bk-terms>`
       *termtype* values = KIND T a1 a2 a3 [a4] [ctx] (may repeat)
         KIND = *angle* (three atom types), *dihedral* or *improper* (four)
         T = the type of a term of KIND whose atom types, in path order, are
           a1 a2 a3 [a4] (an improper's centre first); * matches any type
         ctx = *any* (default), *intra* or *inter* (the context of the
           term's managed bonds), *open* or *closed* (the state of the unit
           of a term with no managed bond).  See
           :ref:`Units, rings and term types by position <bk-units>`
       *unit* values = *mol* or i_name, then optionally *maxatoms* N
         *mol* = the unit of an atom is its molecule ID
         i_name = the unit is the custom integer vector i_name of
           :doc:`fix property/atom <fix_property_atom>`, created with *ghost yes*
         *maxatoms* N = the most atoms a unit with open and closed terms may
           hold (default 64)
       *director* values = T *bisector* BT or T *dipole* (once per T)
         T = atom type (1-Ntypes or type label)
         *bisector* BT = the director of an atom of type T is the sum over its
           bonds of type BT of the unit vectors from the partner to the atom.
           BT must be a bond type the fix does not manage
         *dipole* = the director is the atom's dipole moment (an atom style
           with a dipole, DIPOLE package).  See
           :ref:`The orientation gate <bk-orient>`
       *ratecap* value = cap
         cap = ceiling on max_i Khat_i * D_sub used by the automatic
           subcycling (0 < cap <= 1, default 0.02).  Khat_i is an upper
           bound on atom i's total rate, so a smaller cap gives shorter
           subwindows and less event truncation.  What that does and does
           not bound is discussed under Description

* one or more channel blocks follow, introduced by *on*, *off*, *exch*, *conv* or *swap2*
* every rule, and every named *path* child, carries exactly ONE rate source

  .. parsed-literal::

       rate source = the Arrhenius fields (default), or *barrier*, or *rate*,
         or *lograte*; each of the last three takes *expr* "E" or *table* file
         A prefac n nexp Ea energy = k = prefac T^nexp exp(-energy/kB T),
           optionally times the Bell factor on *off* rows
         A prefac [n nexp] *barrier* *expr* "E" | *table* file
           = log k = log(prefac) + nexp log T - B/(kB T), with the effective
             barrier B from the expression or table (energy units)
         *rate* *expr* "E" | *table* file = k itself, per eligible candidate,
           in inverse time units.  An explicit zero is a legitimate rate
         *lograte* *expr* "E" | *table* file = log of that same number
         Expressions see T (the rate temperature), p (the prescribed pressure
           control) and t (the protocol time), with + - * / ^, parentheses and
           exp log log10 sqrt abs min max step.  step(x) is 0 for x < 0 and 1
           otherwise, which is how a piecewise protocol is written
         Expressions also see live counts: nbK, the managed
           bonds of bond type K now, ncQ, the candidates of rule Q now (rules
           numbered from 0 in command order), and nc, the candidates of the
           expression's own rule.  A *temp* *protocol* or *press* expression
           refuses them.  See :ref:`live counts <bk-counts>`
         Expressions of *on*, *off* and *conv* rules also see r, the separation
           of the candidate pair at the frozen geometry of the window.
           See :ref:`r in a rate law <bk-r>`
         ...and cos_i and cos_j, the cosines between each
           end's director and the direction to the other end.  See
           :ref:`The orientation gate <bk-orient>`
         A *rate* or *lograte* source forbids A, n and Ea; every supplied source
           forbids *bell*, and requires a uniform rate temperature (*temp*
           *target* or *temp* *protocol*).  Two descriptions of one number are
           refused rather than multiplied
* on channel values and keywords:

  .. parsed-literal::

       *on* btype B itype I jtype J gate R1 R2 (or rc RC) A prefac n nexp Ea energy
           [maxbond MI MJ] [coord CI CJ] [state SI SJ] [orient THI THJ]
         btype = type of the created bond (integer or type label)
         itype, jtype = eligible atom types (1-Ntypes or type label)
         gate R1 R2 = create only when the pair separation lies in [R1, R2]
           (distance units; required in *gate* mode)
         rc RC = proposal sphere for *metropolis* mode (distance units)
         A = rate prefactor (inverse time units)
         n = temperature exponent of the rate law
         Ea = activation energy (energy units)
         maxbond MI MJ = maximum number of managed bonds per itype / jtype
           atom (0 = unlimited); the count includes managed bonds of ALL
           bond types handled by this fix, not only btype of this row
         coord CI CJ = row applies only when the current managed coordination
           numbers of the itype / jtype atom equal CI / CJ (* = any)
         state SI SJ = row applies only when the *statevar* values of the
           itype / jtype atom equal SI / SJ (* = any)
         orient THI THJ = create only when the itype end's director lies
           within THI degrees, and the jtype end's within THJ degrees, of
           the direction to the other end (each in (0, 180], or *none*).
           Needs *director*.  See
           :ref:`The orientation gate <bk-orient>`

* off channel values and keywords:

  .. parsed-literal::

       *off* btype B A prefac n nexp Ea energy [bell XD] [coord CI CJ] [state SI SJ]
         btype = type of the broken bond
         (there is no off cutoff.  *rc* belongs to *on* and *exch* only; in
           *gate* mode an off rule takes its distance condition from the on
           rule of the same bond type, and the *orient*
           cones of the on rules of that type.  See Restrictions)
         bell XD = multiply the rate by exp(f XD / kB T), where f is the
           instantaneous bond tension dU/dr (activation length, distance units)
         coord, state = as for *on*, applied to the two bonded atoms

       *off* btype B [coord CI CJ] [state SI SJ] pathways NP &
         path LABEL A prefac n nexp Ea energy [bell XD] ... (NP times)
         = one off RULE with NP competing child pathways.  The parent owns
           everything that decides whether the rule applies (bond type,
           coordination, state, and in gate mode the inherited shell); each
           child owns only a rate and a unique label.  Eligible child rates
           ADD: the bond breaks at K = sum_p k_p and the pathway is then
           drawn with probability k_p/K, with the shared acceptance test
           applied once.  A parent carrying pathways must not also carry
           A, n, Ea or bell, and labels must be unique; both are errors,
           never silently merged.  Parent rules are still tried in command
           order and the first match wins, so overlapping RULES never sum.

* exch channel values:

  .. parsed-literal::

       *exch* btype B ktype K rc RC [*rmin* R0] [*keeper* I] [*maxbond* MC] [*class* F T] [*molecule* M] A prefac n nexp Ea energy
         btype = type of the exchanged bond
         ktype = atom type of the attacker C
         rc = both the A-C and the A-B separation must lie inside rc
           (distance units)
         rmin R0 = both separations must also be at least R0, so the zone is
           the shell R0 <= r <= rc (distance units, 0 < R0 < rc).  Without
           it the zone is the ball inside rc.  Refused in
           *mode* *equilibrium*
         keeper = atom type of the end A that keeps the bond (optional;
           without it either end of the bond is offered as A)
         maxbond MC = admit an attacker carrying fewer than MC managed bonds,
           of any type this fix manages, which it keeps (one value, at least
           1).  Without it MC is 1: the attacker must be free.
           See :ref:`A bonded attacker <bk-bonded-attacker>`
         class F T = admit only events that remove a bond of context F and
           make one of context T, each *intra* (both ends in one unit),
           *inter* or *any* (needs *unit*).  Ring closure is
           *class inter intra*, ring opening *class intra inter*
         molecule M = *same*: keeper and attacker in one connected piece of
           the bond graph; *diff*: in two; *any* (default).
           See :ref:`Units, rings and term types by position <bk-units>`

* conv channel values:

  .. parsed-literal::

       *conv* btype B1 to B2 rate-source
         btype = type of the bond that converts (the source type)
         to B2 = the type it becomes; B2 must differ from B1
         rate-source = the Arrhenius fields or a supplied source, as above
           (*mode* *direct*); none in *mode* *equilibrium*
         Every live bond of type B1 between two atoms of the group is a
           candidate.  Both endpoints stay connected throughout: there is no
           unbound intermediate.  The other direction is a separate rule.

* swap2 channel values:

  .. parsed-literal::

       *swap2* btype B [B2] rc RC [itype I jtype J] [allow I J BT ...] [molecule M] rate-source
         btype = type of the two bonds that exchange partners.  With a second
           type B2 the rule takes one bond of each type (see
           the swap between two bond types below)
         rc = the two removed and the two created pairs must all lie inside
           rc (distance units)
         itype I jtype J = optional unordered atom-type pair that every
           removed AND created edge must join (I = J allowed); without it any
           types qualify
         allow I J BT = (with B2 only, may repeat) an edge of bond type BT
           may join atom types I and J.  Given once, every removed and created
           edge must be listed for its own type, on top of itype/jtype
         molecule M = *same* or *diff*: the two removed bonds in one connected
           piece of the bond graph or in two
         rate-source = as for *conv*
         Two disjoint live bonds A-B and C-D of type B become A-C and B-D, or
           A-D and B-C, in ONE event; each product matching is its own
           candidate at the supplied rate.  No free site is needed.

* every rule may change the atom types of the beads it reacts:

  .. parsed-literal::

       *newtype* WHO T   (repeatable, once per WHO)
         T = the atom type the bead takes at the event (1-Ntypes or type label)
         WHO on *on*, *off*, *conv* and *swap2* = an atom type: every
           reacting bead of that type takes type T.  On *on*, and on a
           *swap2* rule that names *itype*/*jtype*, WHO must be one of them
         WHO on *exch* = *keeper*, *departing* or *attacker*: the bead in
           that role takes type T, whatever its type
         A bead whose type or role is not named keeps its type.  On a rule
           with *pathways*, *newtype* is written before *pathways*

* every rule that makes, breaks or moves a bond declares the angle, dihedral
  and improper terms its bonds carry (see :ref:`Angle, dihedral and improper terms <bk-terms>`):

  .. parsed-literal::

       *angle* T | none | bytype      (and the same for *dihedral* and *improper*)
         T = the angle (dihedral, improper) type of every such term through
           a bond of this rule's bond type (1-Ntypes or type label).  Bond
           types may declare different types, and a term through
           differently declared types takes *termmix*.  A matching
           *termtype* entry comes first
         none = no term of that kind rests on a bond of this type
         bytype = terms of that kind rest on bonds of this type, and the
           *termtype* table alone gives their type
         Required on *on*, *off*, *exch* and *swap2* for each kind whose
           style the model defines, and refused on *conv*

* every rule may multiply its rate by its local environment (see
  :ref:`Local rate modifiers <bk-modifiers>`):

  .. parsed-literal::

       *catalyst* T R a    *coop* R b   (each at most once per rule)
         *catalyst* = multiply the rate by (1 + a n), n = the atoms of type T
           within R of a reference bead of the candidate
         *coop* = multiply the rate by (1 + b m), m = the managed bonds with
           an end within R of a reference bead of the candidate
         T = atom type (1-Ntypes or type label)
         R = radius (distance units, positive)
         a, b = factors (dimensionless, finite).  A negative one is an
           inhibitor: its factor is clamped at zero
         The reference beads are both ends of an *on*, *off* or *conv*
           candidate, the keeper of an *exch* candidate and all four beads of
           a *swap2* candidate.  The candidate's own beads are never counted.
           On a rule with *pathways* the keyword may be written in the parent
           or in a *path* block and multiplies every child

* every rule but *conv* may attempt per site rather than per candidate
  (see :ref:`Per-site proposals <bk-persite>`):

  .. parsed-literal::

       *site* who    *choose* how
         who = *i*, *j* or *both* on *on* (*site* alone means *both*), *atom*
           on *off* and *swap2* (*site* alone means *atom*), *keeper* or
           *attacker* on *exch* (required)
         how = *uniform* [*self*] or *nearest* R0 or *lowest*
           *uniform* = each candidate of the site with weight 1/(their number)
           *uniform* *self* = on an *exch* rule with *site* *keeper* only: the
             keeper's departing partners join the draw as null outcomes, so
             each candidate weighs 1/(their number + n0), n0 the departing
             atoms that could be drawn back (see
             :ref:`The old partner in the draw <bk-self>`)
           *nearest* = the candidate whose separation from the site lies
             nearest R0 (distance units, >= 0)
           *lowest* = the candidate whose partner has the lowest atom ID
         *choose* needs *site*, and *site* without *choose* means *uniform*

.. _bk-scope:

Keyword scope
"""""""""""""

A selector is accepted only inside the rule kinds listed here.  Anywhere
else it is an unknown-keyword error, with one exception noted under
Restrictions.

.. list-table::
   :header-rows: 1
   :widths: 18 12 12 12 46

   * - keyword
     - *on*
     - *off*
     - *exch*
     - note
   * - *btype*
     - yes
     - yes
     - yes
     - required in every rule
   * - *itype*, *jtype*
     - yes
     - no
     - no
     - required for *on*
   * - *ktype*
     - no
     - no
     - yes
     - required for *exch*
   * - *keeper*
     - no
     - no
     - yes
     - optional on *exch*; restricts the end that keeps the bond
   * - *class*
     - no
     - no
     - yes
     - optional on *exch*; needs *unit*
   * - *molecule*
     - no
     - no
     - yes
     - optional on *exch* and *swap2*
   * - *gate*
     - yes
     - no
     - no
     - required for *on* in *gate* mode
   * - *rc*
     - yes
     - no
     - yes
     - required for *exch*; for *on* it is an alternative to *gate* and is
       refused in *gate* mode
   * - *rmin*
     - no
     - no
     - yes
     - optional on *exch*: the inner radius of the zone on both
       separations.  Refused in *mode* *equilibrium*
   * - *maxbond*
     - yes
     - no
     - yes
     - counts managed bonds of every bond type this fix handles.  Two values
       on *on* (MI MJ, 0 = unlimited), one on *exch* (MC, the attacker's
       cap, at least 1)
   * - *coord*, *state*
     - yes
     - yes
     - no
     - *state* also needs the global *statevar*
   * - *bell*
     - no
     - yes
     - no
     - rule or *path*; Arrhenius source only
   * - *A*, *n*, *Ea*
     - yes
     - yes
     - yes
     - rule or *path*
   * - *barrier*, *rate*, *lograte*
     - yes
     - yes
     - yes
     - rule or *path*; at most one per rule or pathway
   * - *pathways*, *path*
     - no
     - yes
     - no
     - the parent then carries no rate of its own
   * - *newtype*
     - yes
     - yes
     - yes
     - also on *conv* and *swap2*; WHO is an atom type, on *exch* a role.
       In *mode* *equilibrium* the types must be a function of the bond
       graph
   * - *angle*, *dihedral*, *improper*
     - yes
     - yes
     - yes
     - also on *swap2*, refused on *conv*.  Required for each kind whose
       style is defined.  Accepted in *mode* *equilibrium*
   * - *catalyst*, *coop*
     - yes
     - yes
     - yes
     - also on *conv* and *swap2*, rule or *path*.  In *mode*
       *equilibrium* the same on every rule that admits another's reverse
   * - *site*, *choose*
     - yes
     - yes
     - yes
     - also on *swap2*, refused on *conv* and in *mode* *equilibrium*.  Not
       with *path* blocks, with *bell*, or with a rate that reads r, cos_i
       or cos_j.  *choose* *uniform* *self* only on *exch* with *site*
       *keeper*, and not with *catalyst*, *coop* or *newtype*
   * - *orient*
     - yes
     - no
     - no
     - refused on *conv* and *swap2* too.  In *gate* and *equilibrium* mode
       *off*, and in *gate* mode *swap2*, take the cones of the *on* rules
       of their bond type.  Needs the global *director*

*conv* accepts *btype*, *to*, one rate source, *newtype*, *catalyst* and
*coop*, and nothing else.  *swap2* accepts *btype* (one type or two), *rc*,
the optional *itype*/*jtype* pair, *allow* on a rule of two types, one rate source, *newtype*, the term declarations,
*catalyst*, *coop*, *site* and *choose*.  Neither takes *bell*, *coord*, *state*,
*maxbond* or *pathways*.  *rc* is refused in *off* and *conv* blocks, which have no
cutoff of their own.

Under *mode* *equilibrium* the rate keywords are refused entirely, along
with *bell*, *coord*, *state*, *statevar* and *pathways*: that mode derives
every event rate.  A formation whose weight depends on how many bonds a site
already holds is written with the global *gcount* instead.  It supports
exactly one *on* rule and one *off* rule on the
formation type, *conv* rules in reciprocal pairs, and *exch* and *swap2*
rules, within the domain stated under Description.

Mutually exclusive choices, all of them errors rather than silent merges:
*Ea* with *barrier*; *A*, *n* or *Ea* with *rate* or *lograte*; *bell*
with any supplied source; a parent *off* rule carrying both *pathways* and
its own *A*, *n*, *Ea* or *bell*; more than one rate source on one rule or
pathway; *site* with *path* blocks, with *bell* or
with a rate that reads r, cos_i or cos_j; *choose* without *site*;
two *orient* angles for one atom type under one bond type.

.. _bk-defaults:

Defaults in one place
"""""""""""""""""""""

.. list-table::
   :header-rows: 1
   :widths: 24 24 52

   * - keyword
     - default
     - if omitted
   * - *rngseed*
     - none
     - error; there is no default seed
   * - *temp*
     - none
     - error; give *target*, *ema*, *chunk* or *protocol*
   * - *mode*
     - *gate*
     -
   * - *accept*
     - *full*
     - the Metropolis dU is the whole change of the event
   * - *mtemp*
     - none
     - the acceptance reads the rate temperature
   * - *termmix*
     - none
     - refused where a mixed term can occur
   * - *termtype*
     - none
     - term types come from the declarations alone
   * - *unit*
     - none
     - *class* and the contexts of *termtype* are refused
   * - *solver*
     - *subcycle*
     -
   * - *press*
     - 0.0
     - rate sources see p = 0
   * - *ratecap*
     - 0.02
     -
   * - *maxevents*
     - 10000000
     - guard on one *ssa* window
   * - *residence*
     - yes
     - changes no event, so a restart may turn it on or off
   * - *statevar*
     - none
     - error only if a rule uses *state*
   * - *elog*, *rxlog*
     - off
     - no log file is written
   * - *n*
     - 0
     - no T^n factor
   * - *bell*
     - 0
     - no force dependence
   * - *maxbond*
     - 0 0 on *on*, 1 on *exch*
     - unlimited valence on *on*, a free attacker on *exch*
   * - *coord*, *state*
     - ``* *``
     - the rule matches at any value
   * - *keeper*
     - none
     - either end of the bond is offered as the one that keeps it
   * - *rmin*
     - 0
     - the *exch* zone is the ball inside *rc*
   * - *class*
     - *any* *any*
     - the rule admits every exchange
   * - *molecule*
     - *any*
     - keeper and attacker may be in one molecule or in two
   * - *newtype*
     - none
     - the rule changes no atom type
   * - *angle*, *dihedral*, *improper*
     - none
     - an error when the model defines a style of that kind, nothing otherwise
   * - *catalyst*, *coop*
     - none
     - the rule's rate is not multiplied
   * - *site*
     - none
     - the rule's rate is that of each candidate
   * - *choose*
     - *uniform*
     - read only with *site*.  Without *self* a keeper's departing partners
       are not in its draw
   * - *director*
     - none
     - no atom type has a direction, and cos_i and cos_j are refused
   * - *orient*
     - none
     - the rule tests the distance alone
   * - *g0*, *nu*
     - none
     - required by *mode* *equilibrium* (*g0* with one managed type), refused otherwise
   * - *gb*
     - none
     - required for each managed type when two are managed in *mode* *equilibrium*
   * - *gcount*
     - none
     - every bond of a type weighs the same whatever the count
   * - *eqdump*
     - off
     - no diagnostic export is written
   * - rate source
     - Arrhenius
     - *A* and *Ea* are then both required

.. _bk-examples:

Examples
""""""""

.. code-block:: LAMMPS

   fix dyn all bond/kinetic 20 rngseed 84297 temp target 1.0 mode gate &
       on   btype 2 itype 3 jtype 4 gate 1.05 1.25 A 0.5  n 0 Ea 6.0  maxbond 1 3 &
       off  btype 2                  A 2.0e-2 n 0 Ea 11.0 bell 0.4 &
       exch btype 2 ktype 4 rc 1.25  A 0.1    n 0 Ea 8.0

   fix fe all bond/kinetic 10 rngseed 918273 temp target 1.0 mode metropolis &
       on  btype 2 itype 3 jtype 2 rc 1.1 A 8.0 n 0 Ea 2.0 maxbond 3 1 coord 0 * &
       on  btype 2 itype 3 jtype 2 rc 1.1 A 2.5 n 0 Ea 2.0 maxbond 3 1 coord 1 * &
       on  btype 2 itype 3 jtype 2 rc 1.1 A 0.8 n 0 Ea 2.0 maxbond 3 1 coord 2 * &
       off btype 2 A 0.5 n 0 Ea 4.0 bell 0.3

   # supplied non-Arrhenius kinetics under a prescribed thermal protocol.
   # mode direct means the expression IS the event rate, so the measured rate is
   # the one that was typed.  The protocol moves the RATE temperature only;
   # if the MD system is meant to heat with it, ramp the thermostat too.
   fix vf all bond/kinetic 10 rngseed 20250909 &
       temp protocol expr "0.7 + 0.5*t" mode direct rxlog vf.rxlog &
       off btype 1 lograte expr "log(40.0) - 1.6/(T - 0.35)"

   # the same law read from a table, with a pressure-shifted barrier.  c_p
   # carries energy/pressure; an activation volume needs the unit system's
   # pressure-volume-to-energy conversion, which the user supplies.
   fix pv all bond/kinetic 10 rngseed 20250909 temp target 1.0 &
       press expr "1.0 + 2.0*t" mode direct &
       off btype 1 A 40.0 barrier expr "3.0 + 0.25*(p - 1.0)" &
       on  btype 1 itype 1 jtype 2 rc 1.2 lograte table k_on.tab

   # a catch/slip bond: two competing dissociation pathways whose total
   # rate has a minimum, so the lifetime rises with force before it falls
   fix cs all bond/kinetic 10 rngseed 5150 temp target 1.0 solver ssa &
       on   btype 1 itype 1 jtype 2 gate 0.6 1.15 A 1.0 n 0 Ea 0.0 maxbond 1 1 &
       off  btype 1 pathways 2 &
         path catch A 4.0 n 0 Ea 0.0 bell -1.0 &
         path slip  A 1.0 n 0 Ea 0.0 bell  1.0

   # a one-sided exchange: a free alkoxy end (type 3) attacks the ester
   # bond and the acyl end (type 2) keeps it, as in transesterification.
   # Without keeper the same row would also let the alkoxy end keep the
   # bond, which makes an alkoxy-alkoxy bond the chemistry does not have
   fix te all bond/kinetic 10 rngseed 660091 temp target 1.0 mode direct &
       exch btype 2 ktype 3 rc 1.14 keeper 2 A 12.5 n 0 Ea 5.0

   # bond-state conversion with prescribed rates: one bond of type 1 becomes
   # type 2 at rate 3 and returns at rate 1, under either solver
   fix cv all bond/kinetic 1 rngseed 20260910 temp target 1.0 mode direct &
       conv btype 1 to 2 rate expr "3.0" &
       conv btype 2 to 1 rate expr "1.0"

   # two-bond exchange among four fully bonded sites, rate 2 per product
   fix sw all bond/kinetic 1 rngseed 20260910 temp target 1.0 mode direct solver ssa &
       swap2 btype 1 rc 1.5 rate expr "2.0"

   # products as types: A (1) and B (2) bond into the product pair A* (3)
   # and B* (4), which breaks back into A and B.  One example per rule:
   # on and off name the bead by its type, the conversion marks the
   # product as aged (types 5 and 6), the exchange hands the bond to a
   # free B, which becomes B*, and frees the old partner as a B again,
   # and swap2 marks the A* beads whose partners it swapped
   fix ty all bond/kinetic 10 rngseed 20261005 temp target 1.0 mode direct &
       on    btype 1 itype 1 jtype 2 rc 1.5 maxbond 1 1 rate expr "2.0" &
             newtype 1 3 newtype 2 4 &
       off   btype 1 rate expr "0.5" newtype 3 1 newtype 4 2 &
       conv  btype 1 to 2 rate expr "0.1" newtype 3 5 newtype 4 6 &
       exch  btype 1 ktype 2 rc 1.5 keeper 3 rate expr "1.0" &
             newtype departing 2 newtype attacker 4 &
       swap2 btype 1 rc 1.5 itype 3 jtype 4 rate expr "0.5" newtype 3 5

   # the four families on four homogeneous sites, every event rate derived from
   # Phi = U + g1 N1 + g2 N2 at one temperature
   fix eq all bond/kinetic 1 rngseed 20260910 temp target 1.0 solver ssa &
       mode equilibrium nu 2.0 gb 1 -1.7 gb 2 -1.1 eqdump mixed.eqd &
       on    btype 1 itype 1 jtype 1 gate 0.0 1.3 maxbond 1 1 &
       off   btype 1 &
       conv  btype 1 to 2 &
       conv  btype 2 to 1 &
       exch  btype 1 ktype 1 rc 1.3 &
       swap2 btype 1 rc 1.3

Complete inputs
"""""""""""""""

The blocks above are command excerpts: they are not input scripts, and
they omit the ``units``, ``atom_style``, ``bond_style``, ``pair_style``,
``special_bonds`` and ``read_data`` settings that any of them needs.  The
following inputs are complete and were run with the DYNBOND executable
that this page documents.

.. list-table::
   :header-rows: 1
   :widths: 34 22 44

   * - input
     - extra files
     - what it shows
   * - ``examples/dynbond/in.vf_protocol``
     - ``data.dimers``
     - a supplied *lograte* expression under a prescribed temperature
       ramp, in *mode* *direct*
   * - ``examples/dynbond/in.vf_table``
     - ``data.dimers``, ``vf_lograte.tab``
     - the same law read from a table, so the two can be compared
   * - ``examples/dynbond/in.pressure_barrier``
     - ``data.dimers``, ``p_of_t.tab``
     - a *barrier* source shifted by a prescribed pressure control
   * - ``examples/PACKAGES/dynbond/in.vitrimer_exchange``
     - ``data.vitrimer``
     - the *exch* channel in a percolating network
   * - ``examples/PACKAGES/dynbond/in.fe_coordination``
     - ``data.fe_coordination``
     - coordination-dependent *on* rows with *maxbond* caps
   * - ``examples/dynbond/four_processes/in.conversion``
     - ``data.pair``
     - one bond converting between two types at rates 3 and 1 (``-var solver``
       selects the solver)
   * - ``examples/dynbond/four_processes/in.swap2``
     - ``data.square``
     - four fully bonded sites exchanging partners in one event
   * - ``examples/dynbond/four_processes/in.mixed_direct``
     - ``data.tetrahedron``
     - all four families competing with prescribed rates
   * - ``examples/dynbond/four_processes/in.mixed_equilibrium``
     - ``data.tetrahedron``
     - the same families with every event rate derived from one target; its
       *eqdump* is read by ``tools/dynbond/dbcheck.py``
   * - ``examples/dynbond/equilibrium/in.two_state``, ``in.three``
     - ``data.two_state``, ``data.three``
     - one pair and three sites in mode *equilibrium*

Each table file must sit in the working directory of the run and must
declare the same unit style as the input, or the fix stops at setup.

Description
"""""""""""

.. _bk-ratelaw:

Create, break, and exchange bonds during a simulation according to physical
rate constants with an Arrhenius temperature dependence,

.. math::

   k(T) = A \, T^{n} \, e^{-E_a / k_B T} ,

optionally multiplied for bond breaking by a Bell factor
:math:`e^{f x_d / k_B T}` in which :math:`f` is the instantaneous bond
tension (positive when stretched) and :math:`x_d` an activation length.
The interface differs from the other topology-changing fixes in what the
user supplies.  :doc:`fix bond/create <fix_bond_create>` and :doc:`fix
bond/break <fix_bond_break>` take a probability applied once per check, so
the realized kinetics depend on *Nevery* and on the timestep unless the
user recomputes the probability for the interval actually used.
:doc:`fix bond/react <fix_bond_react>` takes a per-check probability too,
but can modify it through variables and its own constraints, including an
``arrhenius`` constraint, so a temperature-dependent conversion is
available there; what it carries into the solver is still a per-check
probability rather than an event rate.  Here the input is a rate with units of
inverse time, and the interval is applied by the fix, so the realized
kinetics do not move when *Nevery* changes.  That is a difference of
interface and sampling.  It is not a claim that the other fixes cannot
represent reversible bonding or alternative pathways.

.. _bk-schedule:

Every candidate event is treated as a Poisson process.  Once every *Nevery*
steps, over a window :math:`D = N_{every}\,\Delta t`, each candidate draws a
tentative event time :math:`\tau = -\ln(u)/k` (the first-reaction method).
Per atom *i* the total rate is :math:`K_i = \sum_j k_{ij}`: an event
fires with probability :math:`1 - e^{-K_i D}` and the specific event is the
one with the smallest draw.  At most one event per atom is executed per
subwindow; conflicting candidates lose and wait.  The subcycle count is
set from a conservative per-atom bound :math:`\hat K_i \ge K_i`: for every
candidate pair the largest rate over all rate-table rows the pair could
match (any coordination or state) is summed, with the Bell factor
evaluated at the frozen window-start tension for every candidate whose
bond type carries a Bell-active *off* row, bonded or not.  A bond formed
during the window therefore breaks with an event rate that the bound already
covers.  The tension is that of the bond type the pair has when the clock
is drawn, read at the frozen separation, so a pair that breaks and
re-forms in one window as another bond type breaks with the Bell factor of
the new type.  The bound of a pair covers every bond type an *on* row can
make for it, with its *on*, *off* and conversion rates, whatever bond type
the pair has at the start of the window, so the bound is conservative.  The
*ssa* solver needs no bound and reads the live
type.  For the exchange channel the bound counts, per atom, the largest
number of managed bonds the atom can carry during the window (its
valence cap, or its current count when no *on* row applies) times the
summed attacker rates around it, in the roles of keeper and of departing
partner, plus the bonds of the keepers around it in the role of
attacker; it is therefore linear in the local number of neighbors.  An
exchange reads the mean temperature of its three atoms.  With a per-atom
temperature (*temp* *ema* or *chunk*) each exchange term of the bound
takes the largest rate over the temperatures of the keeper and its
neighbors inside the exchange cutoff, which hold all three.  For the two-bond
exchange the bound
counts, per atom, its bonds times the bonds its proximity neighbors inside
*rc* can carry, summed (at least one per neighbor), times the summed
*swap2* rates: a swap of the atom takes one of its bonds, one neighbor as
the new partner and one of that neighbor's bonds.  The
neighbors it counts are those of a type a rule can involve: an atom of a
type no *on* or *swap2* rule names, nor any type it can reach under
*newtype*, can never be the new partner of a swap, so it is left out of the
proximity graph and the pair search altogether (an *exch* rule, or a
*swap2* rule without *itype*, keeps every type).  Such atoms in
the group of the fix change neither the subwindows nor the events.  The
*metropolis* acceptance of a swap is
at most one, so it leaves this term as it is.  A swap reads the mean
temperature of its four atoms, which lie at most two proximity steps from
each other, so under a per-atom temperature the term takes the largest
rate over the temperatures within two steps of the atom.  That is the only
widening, and it matters only for a rate law not monotonic in the
temperature (*n* < 0 with *Ea* > 0), because for a monotonic one the
hottest or coldest atom's own term already covers the mean.  In a test
such a law runs 1 subwindow with each atom's own temperature,
where 47 are needed.  The
bound ignores *keeper*, so a one-sided rule is bounded by the two-sided
rate it restricts: still an upper bound, and a subwindow count at least as
fine as the rule needs.  If
:math:`\max_i \hat K_i \, D` exceeds the *ratecap* value (default 0.02) the
window is subcycled automatically so that the constraint holds per
subwindow.  (Consequently, an *on* row that admits bond formation far from
the bond minimum of a Bell-active bond type demands many subwindows; the
fix reports an impossible subcycle count as an error rather than
under-resolving the immediate re-break.  The limit is 500 000 subwindows
per window, so
that the largest :math:`\max_i \hat K_i \, D` a run may reach at the default
cap is 10 000.)

The one-event-per-atom-per-subwindow rule is an approximation, and
*ratecap* is the knob that controls it.  In a subwindow of length
:math:`h` a candidate fires at most once, and the atoms of an event are
locked until the subwindow ends.  On an isolated site whose exits total
:math:`k` this makes the dynamics seen at subwindow boundaries a chain with
exit probability :math:`p = 1 - e^{-k h}` per subwindow, and every bias
follows: the realized rate of a channel is its input times
:math:`p/(k h)`, low by about :math:`k h/2`.  The mean lifetime of a state
is :math:`h/p`, long by about :math:`k h/2`.  And a two-state equilibrium
fraction is :math:`p_{on}/(p_{on} + p_{off})` instead of
:math:`k_{on}/(k_{on} + k_{off})`.  Because :math:`h` is set by the
bound and not by the rate that fires, :math:`k h` is at most the cap times
:math:`k/\hat K`, and that ratio is the family's: measured on frozen,
isolated sites, against the exact solver, with the chain matching to the
fourth digit,

.. list-table::
   :header-rows: 1

   * - family (isolated site)
     - :math:`k/\hat K`
     - realized rate at cap 0.1
     - at cap 0.02
   * - pair, *on* 1 and *off* 2
     - 1
     - *off* -4.7 %, bonded lifetime +4.8 %, bonded fraction +1.7 %
     - *off* -0.7 %, lifetime +0.5 %
   * - *swap2*, three matchings
     - 2/3
     - -3.2 %
     - -0.7 %
   * - *exch*, symmetric triple
     - 1/3
     - -1.6 %
     - -0.3 %

In a network the bound sums every candidate at its largest rate, so the
ratio is smaller, but a candidate that loses its atom to an earlier event
waits for the next subwindow, which adds: a dense *swap2* network lost
6.1 % at the cap of 0.1 and 1.5 % at 0.02.  None of this is a bound on an
arbitrary observable.  Establish convergence for the quantity you report
by rerunning at a smaller *ratecap* and comparing against your statistical
error.  Cost grows linearly with the subcycle count, which matters only
when the reactions dominate a run: on the benchmark networks the default
of 0.02 cost no measurable time against 0.1, and on frozen reaction-only
fixtures 1.8 to 3.7 times the loop time.

*ratecap* is not part of the restart record or its digest, so a restart
may continue under a different *ratecap*, and from the restart on its event
stream differs from the one the original value would have produced.

Candidates are enumerated over the atoms of the fix group, so define the
fix on the group of atoms that can react rather than on *all*.  On a
10 000-bead melt whose chain ends alone react, the fix cost 6.0 ms per
step on *all* and 0.96 ms on the end beads, with the same events.
Atoms outside the group still count for *catalyst* and *coop*.

The uniform deviates come from a counter-based Philox 4x32-10 generator
keyed on (smallest global ID, largest global ID, timestep, channel,
subcycle).  Every MPI rank that can see a candidate therefore draws
bitwise-identical numbers with zero communication, which makes event
sequences independent of the domain decomposition.

.. _bk-sampling:

*The ssa solver.*  With *solver* *ssa* the window is not subdivided.  At
frozen positions, rate temperatures and externally supplied state, every
eligible event is enumerated from the live topology with its accepted
event rate :math:`h_e = k_e a_e`, where :math:`a_e` is one in *gate* mode and
:math:`\min[1, e^{-\Delta U_e/k_B T}]` in *metropolis* mode.  The waiting
time is drawn as :math:`\Delta s = -\ln(u)/H` with :math:`H = \sum_e h_e`,
the event is chosen with probability :math:`h_e/H`, and after every event
the whole candidate list and all event rates are rebuilt.  An atom may react
any number of times in one window.  There is no per-atom lock, no second
acceptance draw, no conflict filter and no *ratecap* truncation, so the
specified reaction process is sampled exactly at frozen outer variables,
up to floating point and RNG precision.  This does **not** make the coupled
MD exact: positions, tension and any driven quantity are still frozen for
the length of a window, and shortening *Nevery* rather than tightening
*ratecap* is what controls that error.  The :ref:`residence diagnostic
<residence>` measures, per rule, whether a window is short against the time
a candidate stays in its reach, and warns when it is not.

Candidate closure matters here.  A bond made by an exchange can lie outside
every *on* rule's support, and its *off* event must still be found at once.
The frozen support of a window is therefore the union of the pair
candidates and the whole exchange proximity graph.  The
subcycle solver closes its support in the same way: every pair an *exch*
or *swap2* event of the window could bond becomes a candidate at the
window start, with its *off* and conversion rates in the bound on the
total rate, so a bond made by an exchange can break in the window that made it
under both solvers.  The *ssa* solver draws from a separate
Philox stream keyed on (seed, timestep, within-window draw index) that does
not overlap the packed row/subcycle counter of the subcycle solver's stream, and the
draws and the selection are made on one rank from an identity-sorted global
event list, so a frozen input gives the same trajectory on any number of
ranks and across a restart on a window boundary.  Accepted event rates are
formed in log space, so a Bell factor that overflows a linear proposal rate
can still combine with an acceptance factor that underflows.

The ssa solver may well be slower than the default; it is a reference
implementation that synchronizes on every event, not a scalable event
queue.

.. _bk-rules:

*Channels.*  An *on* block creates bonds of *btype* between eligible type
pairs whose separation lies inside the gate shell, respecting the *maxbond*
valence caps.  An *off* block breaks existing bonds of *btype*, either at a
single rate or, with *pathways*, as competing child pathways whose rates
add.  An *exch*
block executes the atomic exchange :math:`A\!-\!B + C \rightarrow
A\!-\!C + B`, conserving the total bond count: the attacker *C* (an atom
of *ktype* carrying fewer than *maxbond* MC managed bonds, none without the
keyword, and none to *A*) must lie inside *rc* of the retained atom *A*, and
so must the departing partner *B*.  Exchange candidates are
generated in every subwindow from a proximity graph, built once per
window from the frozen geometry (every pair inside *rc*), and from the
live bond state: every live bond *A*--*B* of *btype* inside *rc*,
combined with every *C* of *ktype* inside *rc* of *A* that carries fewer
than MC managed bonds, and no bond to *A*, at that subwindow.  Without *keeper*, every endpoint of every
live bond of *btype* is offered as *A*, which is what a symmetric chemistry
wants: a free thiolate displaces either partner of a disulfide.  With
*keeper* *I* only an atom of type *I* is offered as *A*, so the rule fires
in one orientation.  That is what a chemistry whose two bonded ends differ
needs.  In transesterification a free hydroxyl attacks the ester and the
acyl end keeps the bond, so with the acyl carbon typed 2, the alkoxy oxygen
typed 3 and the free hydroxyl also typed 3, the row is *exch* *btype* 2
*ktype* 3 *rc* RC *keeper* 2; without the keyword the same row also fires
the orientation in which the alkoxy end keeps the bond and makes an
alkoxy-alkoxy bond that the chemistry does not have.  A bond of type *B*
carries the endpoint types of the *on* rules that make it and of the graph
the run started from, and nothing else, as long as no rule changes atom
types, since *exch* and *swap2* preserve the bond type.  So a *keeper* that
is neither an endpoint type of an *on* rule for *B* nor the type of an end
of some *B* bond in the initial graph could never fire, and is refused at
setup.  A *conv* rule into *B* lifts the check, since the endpoint types
then come from wherever that bond came from, and so does a *newtype* that
produces the keeper type, since a bead can take that type at any event.  The reverse move of an executed
exchange, and attacks on a bond formed or exchanged during the window,
are therefore proposed from the next subwindow on, with the same frozen
geometry.  Because both separations must lie inside *rc*, the cutoff
never excludes the reverse move.

.. _bk-newfamilies:

*Bond-state conversion and two-bond exchange.*  Two further graph
operations complete the four reaction families.  A *conv*
block changes the type of an existing bond in place: every live bond of
the source type between two atoms of the group is a candidate, the two
atoms stay connected throughout, and the bond's new type takes effect at
once, so within the same window its eligibility for dissociation, exchange,
a further conversion or a swap is read from the new type.  A *swap2* block
replaces two disjoint live bonds of one type, :math:`A\!-\!B` and
:math:`C\!-\!D`, by :math:`A\!-\!C, B\!-\!D` or by
:math:`A\!-\!D, B\!-\!C` in one event, when all four removed and created
pairs lie inside *rc*; each product matching is one candidate, so a
quartet of equivalent sites has two swap exits, and no site needs to be
free.  Candidates come from the same proximity graph as the *exch* rule
and from the live bond state, each distinct product matching entered once
whatever order the bonds or their endpoints were listed in.  A product pair
already joined by a bond of any type, a self-edge, four atoms that are not
distinct, or a product edge whose atom types are excluded by the optional
*itype*/*jtype* pair is not a candidate.

.. _bk-swap2-cross:

*A swap between two bond types.*  ``swap2 btype B1 B2`` takes
one live bond of type B1 and one of type B2 and makes one of each, so the
count of every bond type is kept and no new type is made.  Changing a bond's
type is the job of *conv*.  Each admitted product matching offers every
admitted assignment of the two types to its two product edges, and each pair
of a matching and an assignment is its own exit at the rule's rate.  Without
a table both assignments are admitted, so a quartet has up to four exits.
That suits two bond types that are two states of one interaction on one kind
of site.  ``allow I J BT`` restricts the atom types an edge of type BT may
join, for a chemistry whose bond type follows from the atom types.  With
crosslinkers X and Y on chain ends E, ``allow E X 1 allow E Y 2`` leaves one
exit per quartet.  An edge must pass *itype*/*jtype* and the table of its own
type.  The removed edges pass the table too, so the reverse of a swap passes
it, and the rule is its own reverse.

A one-type *swap2* rule on B1 may stand beside a rule of B1 and B2, and two
rules of one pair of types are refused.  The term declarations of a rule of
two types take two values per kind, in the order of its bond types, such as
``angle 1 2`` or ``angle none none``, each checked against the other rules of
its type, and one value is refused.  A rule of two types refuses *newtype*,
and a *bell* factor anywhere in the fix is refused beside it, as beside
*conv*.  *allow* is refused in *mode* *equilibrium*, which admits a rule of
two types on the reactive pair through *itype*/*jtype*.  In *gate* mode each
edge must lie in the shell of the *on* rule of its own type, and both types
need one.

The *elog* line of a rule of two types gains the type ``id1``-``id3`` took,
after ``id4``.  The *rxlog* ``E`` line carries the types of ``id1``-``id2``
and ``id1``-``id3`` in its ``bt_from`` and ``bt_to`` columns, the other two
edges taking the other type of each pair, and the *eqdump* ``H`` line the
same in its two type columns.  The rule's *rxlog* ``S`` line ends with
``btype2 B2`` and its table.  The second type, the table and the second
declarations enter the restart digest only when set.  The subcycle bound
counts a matching as two exits when some atom-type pair admits both types,
and as one otherwise.  The live count *ncQ* counts exits.

A bond type here is a coarse-grained interaction state, not a chemical
bond order.  No atom is retyped unless a rule carries *newtype* (below),
no charge changes, and angle, dihedral and improper terms change only as
the rules declare (below).  This is not an atomistic reaction engine, for
which :doc:`fix bond/react <fix_bond_react>` exists.

.. _bk-terms:

*Angle, dihedral and improper terms.*  A term that contains
a managed bond is a function of the bond graph.  A path of bonds carries a
term of a kind if and only if it contains at least one managed bond and
every managed bond in it is of a bond type declared for that kind.  The
term then has the type its managed bond types declare, or, when they declare
different types, the type *termmix* gives that set of bond types.  Unmanaged
bonds carry every kind, and a term
that contains no managed bond is never touched.  The paths are an angle
X-A-B (two bonds), a dihedral W-X-A-B (three bonds, four distinct atoms)
and an improper with a centre and any three of its bonded neighbours, the
centre being atom 1, as in :doc:`fix bond/create <fix_bond_create>` and
:doc:`fix bond/break <fix_bond_break>`.  At an event:

.. list-table::
   :header-rows: 1
   :widths: 14 38 48

   * - rule
     - terms removed
     - terms added
   * - *on* A-B
     - none
     - every carried path through A-B after the event
   * - *off* A-B
     - every term containing A-B
     - none
   * - *exch* A-B + C
     - every term containing A-B
     - every carried path through A-C after the event
   * - *swap2*
     - the terms containing A-B or C-D
     - the paths through A-C or B-D after the event
   * - *conv*
     - none
     - none: the bond keeps its atoms and its terms

Every rule that makes, breaks or moves a bond says what its bond type
carries, per kind: *angle* T or *angle* none, and the same for *dihedral*
and *improper*.  All rules that act on one bond type give the same value.
A *swap2* rule of two bond types gives two values per kind, one for each
type in the order of *btype*.
Each managed bond type may declare its own type of a kind.
A term whose managed bond types declare
the same type has it.  A term through managed bond types that declare
different types takes the type ``termmix KIND T b1 b2 [b3]`` gives that set
of bond types, so that its type is a function of the graph and never of
which bond came first.  Setup requires the entry wherever it can tell that
such a term can occur: two bond types that can end on one atom type, from
their *on*, *exch* and *swap2* rules (an unset keeper or *swap2* type stands
for every type), the bonds in the data, a *conv* passing its types on and
every type *newtype* can make, for an angle, three such at one atom type for
an improper, and a first and last bond each meeting a middle bond of any type
for a dihedral.  It names the bond types, their declarations and the entry to
add.  A term setup could not foresee stops the run at its event with the same
message.  Setup sees the rules, the data, *conv* and *newtype*, but not the
bonds that other fixes, such as :doc:`fix bond/create <fix_bond_create>`,
make during a run, and this stop covers terms through those.  A *conv*
keeps the bond's atoms, and the terms through it take the declarations of
its new type: a term of another type is retyped, one of a kind the new type
declares *none* is removed and one it declares is added, and the event books
the energy of each change, as the other families do.  A bond type only *conv*
reaches takes the declaration of
the type it comes from.  *none* is checked: setup verifies that the terms
on managed bonds of the initial topology are exactly the ones the
declarations derive, and refuses the run otherwise with the counts of the
terms missing, extra, of the wrong type, stored twice or (impropers) not
in the order centre then the other three by increasing ID, and one example
of each.  The same check runs after :doc:`read_restart <read_restart>`.
A Kremer-Grest backbone with angle stiffness and managed sticker bonds
passes it with *angle* *none* on every rule.

The energy of the terms an event adds, minus that of the terms it
removes, at the frozen geometry, enters the event :math:`\Delta U`: the
audit, the *dU* column of the logs and the acceptance of *mode*
*metropolis* all include it.  Under *solver* *ssa* each event is taken
against the graph it finds.  Under *subcycle* every event of a subwindow
is taken against the graph at the start of the subwindow.  Two events of
one subwindow share no atom, so they can meet only in a dihedral whose
first and last bonds they edit, and that difference is added to the later
event after the subwindow, so that the audit is the sequential change.
The *metropolis* acceptance is decided without it, a subwindow effect that
shrinks with *ratecap*.  An angle's energy comes from the style's
``single()``, a dihedral's or an improper's from the style's own
``compute()`` on a one-entry list, with every piece of state the call
touches restored.  The stored term arrays follow the graph at the end of
every window with an event, on the owner of each term's storage atom
(atom 2 with *newton_bond* on, every atom with it off), in the way
:doc:`fix bond/create <fix_bond_create>` and :doc:`fix bond/break
<fix_bond_break>` update theirs.  Nothing in this is random, so the term
lists are the same on any number of ranks.

.. _bk-units:

*Units, rings and term types by position.*  A bond inside
one repeat unit and a bond between two units can join the same bead
types.  In poly(thioctic acid) both are S1-S2 disulfide bonds: one closes
the five-membered dithiolane ring of a single unit, the other is the
junction of the chain.  They differ in their angles and dihedrals and in
their chemistry, and a free sulfur end that attacks a junction can close a
ring (a backbite), open one, or exchange with another chain.  Three
keywords tell these apart.

``unit mol`` (or ``unit i_name``) gives every atom a unit, an integer that
never changes: the molecule ID of the data file written as the repeat-unit
index, or a custom integer vector.  Molecule IDs of chains go stale after
an exchange, unit IDs do not, because an atom never changes unit.  A unit
number is 0, for an atom in no unit, or positive; a negative one stops the
run.  The custom vector must be created with *ghost yes*, since the unit
of a ghost atom decides the context of a bond to it.  A managed bond whose
two ends share a unit other than 0 is *intra* (a ring bond), any other is
*inter* (a junction).  A unit is *closed* while it holds an intra
managed bond and *open* otherwise.

``class F T`` on an *exch* rule admits only the events that remove a bond of
context F and make one of context T.  With a free S2 end attacking the
junction S2-S1 of its own unit's S1, *class inter intra* is ring closure;
its reverse, the freed end attacking the ring bond, is *class intra inter*,
ring opening; *class inter inter* is exchange between units.  Each can
carry its own rate, but then the stationary ratio of closed to open units
in *mode metropolis* is :math:`(k_\mathrm{close}/k_\mathrm{open})\,
e^{-\Delta U/k_BT}`, not the Boltzmann ratio of the ring energy alone.
Equal rates give the Boltzmann ratio; unequal rates add a free-energy
offset of :math:`-k_BT\ln(k_\mathrm{close}/k_\mathrm{open})` to the
closed state.  In *mode metropolis* setup warns when a rule's
reverse class has no rule, since its events could not be undone.  In
*mode equilibrium* the reverse of every move must be admitted by its own
rule, so only *class inter inter* and *intra intra* (or no class) are
accepted there.

``termtype KIND T a1 a2 a3 [a4] [ctx]`` gives the type of a term from the
atom types of its path, in order, and its context.  It is read first, in
command order, for every term the declarations carry (a term through at
least one managed bond, each declared for the kind); when no entry matches,
the declarations give the type.  A rule that declares
``angle bytype`` says that its bond type carries angles and that only the
table gives their type: a path that no entry matches stops the run with
the entry to add.  The context of a term through managed bonds is *intra*
when all of them are intra, *inter* when all are inter, and mixed when it
has both, which only an *any* entry matches.  An entry with
*any*, the default, matches all three, and never the open and closed lookups
of the unit terms below.  So the left and right junction angles R1-S2-S1 and
S2-S1-R2 can have their own types, and the ring's angles over the same
atom types theirs:

.. code-block:: LAMMPS

   fix ring all bond/kinetic 1 rngseed 1 temp target 300 mode metropolis solver ssa &
       unit mol &
       termtype angle 3 R1 S2 S1 inter  termtype angle 4 S2 S1 R2 inter &
       termtype angle 7 R1 S2 S1 intra  termtype angle 8 S2 S1 R2 intra &
       termtype angle 1 S1 R2 R1 open   termtype angle 5 S1 R2 R1 closed &
       termtype angle 2 R2 R1 S2 open   termtype angle 6 R2 R1 S2 closed &
       termtype dihedral 2 * * * * inter  termtype dihedral 4 * * * * intra &
       exch btype SS ktype S2 keeper S1 rc 3.0 class inter intra rate expr "1e-3" &
           angle bytype dihedral bytype &
       exch btype SS ktype S2 keeper S1 rc 3.0 class intra inter rate expr "1e-3" &
           angle bytype dihedral bytype

A term with no managed bond, all of whose atoms lie in one unit, is a
*unit term* when it matches an *open* and a *closed* entry of different
types; one that matches only one of the two stops the run.  The ring's
own angles that hold no S-S bond (S1-R2-R1 and R2-R1-S2 above) are unit
terms: a closed ring bends them to about 90 degrees where the open unit
does not.  An event that closes or opens a unit retypes every unit term of
that unit, and books each change in :math:`\Delta U` as the difference of
its energies at the frozen geometry, as a *conv* retypes the terms through
its bond.  Unit terms are never added or removed.  The setup check covers
them: each must exist with the type its unit's state gives.  The unit's
atoms are found by walking the bonds that stay inside it, from both ends
of the event's bond, so a unit held together only by its ring bond is
found whole.  Every rank that owns an atom of a unit must hold the whole
unit, owned or ghost, and so must every rank that computes the energy of
a move that edits a bond inside the unit: a closure or an opening, an
exchange between two ring bonds of one unit, a *conv* or *swap2* on a ring
bond.  Under *solver ssa* with *mode metropolis* or *equilibrium*, or
with *eqdump*, that is every candidate move, fired or not.  So the
communication cutoff must reach across a unit from each of its atoms and
from every atom of such a move: about *rc* plus the span of a unit, and
one bond length more for *swap2*.  Otherwise setup, or the move, stops
with a message that names the cutoff.  Any other rank ignores the unit.  A unit may hold at most 64 atoms (*maxatoms* raises it).
Setup leaves out of the check, on every rank, a unit with more atoms than
that, and a unit with no atom that has a managed bond or is of a type a
rule names (an attacker, keeper, *itype* or *jtype*), which no event can
close or open; a long chain with its own molecule ID is such a unit.  An
event that closes or opens a unit past the limit stops the run.

So the whole ring strain of a closure enters the acceptance: the ring
angles and dihedrals through the new bond (by *termtype*), the unit terms
retyped, and the junction terms removed.  A detailed-balance test closes
and opens 125 frozen rings whose closed state is higher by exactly
:math:`\varepsilon`, placed either on the unit terms or on the ring terms:
the closed fraction is :math:`1/(1+e^{\varepsilon/k_BT})` within its
statistical error under both solvers, against the 1/2 a dU without the
terms would give.

``molecule same`` or ``molecule diff`` on an *exch* rule admits an event only
when keeper and attacker are in one connected piece of the bond graph, or
in two; on a *swap2* rule, when its two removed bonds are.  The fix labels
the pieces itself (all bonds, every type) at every window start, and under
*solver ssa* again after every event, so the filter is exact there.  Under
*solver subcycle* a later event of a window reads the labels of the
window start, and setup says so.  An exchange inside one molecule can cut
it in two, for example a backbite that closes a ring and releases the rest
of the chain, and its reverse is then between two molecules.  So the
filter does not admit the reverse of every move: *mode equilibrium*
refuses it, *mode metropolis* warns, and the entropy column of such an
event is undefined.  For ring closure and opening use *class*, which is
exact and reversible.  Labelling costs a few passes over the bonds with
communication, once per window, and under *ssa* once per event.

*termtype* cannot be combined with *newtype*: a term type
that depends on atom types would change when a bead is retyped, which the
stored terms do not follow.

.. _bk-newtype:

*Type change on reaction.*  A rule with *newtype* changes the
atom type of the beads it reacts, at the event, in the way :doc:`fix
bond/create <fix_bond_create>` does with *iparam* and *jparam*.  Products,
states and catalysts can then be written as types, and every rule keyed on
types (an *on* rule's *itype*/*jtype*, an *exch* rule's *ktype* and
*keeper*, a *swap2* rule's pair) reads the new types from the next
subwindow on, and under *solver* *ssa* from the next event on.  On *on*,
*off*, *conv* and *swap2* the bead is named by its type, because those
rules can tell their beads apart only by type.  On *off*, *conv* and
*swap2* the map applies to whichever reacting bead has type WHO, and a bond
whose two ends both have type WHO changes both.  On *exch* the bead is
named by its role, because a symmetric exchange can have one atom type in
two roles.  For example *exch* *btype* 1 *ktype* 2 *keeper* 3 *newtype*
*departing* 2 *newtype* *attacker* 4 hands the bond of a product bead A*
(type 3) from its old partner, which leaves as a free B (type 2), to the
attacker, which joins as a B* (type 4).

The window stays closed under type changes, as it is under exchange.  The
types a bead can reach through the maps of all rules are worked out once,
and a pair enters the window's candidate support if an *on* rule admits a
type pair the two beads can reach, not only the one they have.  The
exchange and swap lists are built every subwindow from a proximity graph
with no type test, so they are closed already.  Whether a candidate is
eligible, and at which rate, is still read from the live types.  So a
chained reaction, where the product types of one rule make another rule
eligible, runs both steps inside one window at the typed rates, under both
solvers.  The per-atom bound that sets the subcycle count covers every type
a bead can reach in the same way.  That bound is a superset, so a fix with
*newtype* may subcycle more finely than the model needs, which costs time
and changes no result.  A map on the *exch* role *departing*, or on
*keeper* when the rule gives no *keeper* type, applies to an end of a live
bond of the rule's bond type.  The reach counts it from
the atom types such an end can have: those of the bonds of that type when
the run starts, the *itype* and *jtype* of an *on* rule that makes the
type, the *ktype* of an *exch* rule of the type (the attacker becomes an
end), closed under *conv* and under every map.  The end types only grow over the
fix's life: a later *run* takes the union with those of the earlier runs,
and a restart file carries them, so a run split in two, or continued from
a restart file, takes the bound and the events of the uninterrupted run.  This
reach holds only while this fix is the one
that changes bonds and atom types, so with *fix bond/create*,
*bond/react*, *bond/swap*, *atom/swap*, *mol/swap*, *neighbor/swap*,
*sgcmc*, *deposit*, *pour*, *gcmc* or a second *fix bond/kinetic* defined
every atom type counts as able to reach the target for the rest of the fix's
life and the log says
so once.  Every window start
checks the live bonds against the end types, and a bond that a source
none of these covers made or retyped (a *fix external* callback, for
example) stops the run, naming it.  How much finer the
bound subdivides than the model needs depends on the model.  A map that
never fires but lets one atom type reach another added 11 % to the
subwindows of a two-dimensional network.  One *departing* map on a chain
whose second step is forty times faster than its first gives 825
subwindows per window where the rates need 205.  The gap comes from an *on*
rule without *maxbond*
that a chain of types can reach (a bead that can become an attacker, then
an end, then depart).  A *maxbond* cap on that rule closes it: with the cap
the run takes 620 subwindows, of which 605 are the second site's own,
and its first site alone takes the 205 its rates need.
A fix with the keyword also asks for its neighbor
list with one cutoff for every type pair, the largest pair cutoff, so that
whether a pair is listed does not depend on its current types.

The event energy :math:`\Delta U` that the audit books, that the *dU*
columns of the logs report and that *mode* *metropolis* weighs includes the
pair energy of the type change: at the frozen geometry, after the bond
change of the event, every pair term of each retyped bead within the
largest pair cutoff, at the new type less at the old one, each type pair
with its own cutoff.  The beads of one event are retyped one at a time, in
tag order.  The 1-2 weight comes from the bond graph after the event, and
every other pair has weight one.  That is exact for a pair style from the
supported set of *solver* *ssa*, no kspace, and unit 1-3 and 1-4
*special_bonds* weights.  Outside it the type change is left out of
:math:`\Delta U`, the audit and the logs, a warning at setup says so, and
*mode* *metropolis* and *mode* *equilibrium* are refused, because they would weigh a
wrong :math:`\Delta U`.  In *mode* *gate* a type change between types
whose pair parameters differ makes the audit nonzero, and that is the audit
doing its job: the energy really changes.

Under the subcycle solver the events of one subwindow involve disjoint
atoms and are applied as simultaneous, as their rates are.  Each event's
type term reads the other beads at their types at the start of the
subwindow.  When two beads retyped by different events of one subwindow
lie within pair range of each other, the sequential energy change differs
by one cross term per such pair, and the fix adds it, after the subwindow,
to the event that comes later in the subwindow's order.  So the audit and
the *dU* column equal the sequential energy change exactly.  The *mode*
*metropolis* acceptance is decided at the event, without that cross term:
it is a subwindow effect, of the same kind as the one-event-per-atom
truncation, and it shrinks as *ratecap* tightens.  Under *solver* *ssa*
every candidate's event rate includes its own type term, read at the current
types, which costs one sum over the pair neighbors of each retyped bead
of each candidate at every enumeration, and only under *mode* *metropolis*
or with *eqdump*.

The type is changed on the owned copy of the atom at the event, and the
ghost copies receive it with the live bond state before the next subwindow
and before the next *ssa* enumeration.  Every window with an event ends in
the reneighboring of fix bond/create, before the next force evaluation, so
the pair lists, whose cutoffs can depend on the type, are rebuilt with the
new types.  The pair energy of a type change is computed by the rank that
counts the event, and under *mode* *metropolis* by every rank that owns a
participant.  Such a rank can hold a retyped bead only as a ghost, and it
then needs that bead's whole pair neighbourhood.  The fix checks this at
the event, over every periodic image of the bead the rank holds, and stops
with an error that names a *comm_modify* *cutoff* at which the run goes on
only if no image has its neighbourhood on the rank.  In parallel, setup
warns when the ghost cutoff is below the reach of the retyping rules plus
the largest pair cutoff plus the skin.  A serial run never needs it.  A
rank that holds a bead only as a ghost reads its separations from shifted
coordinates, so with *newtype* the *dU* column and the audit agree across
rank counts to round-off, not bit for bit: on a lattice of 4096 beads one
*dU* of 12164 differed in its last printed digit on four ranks.  The event
sequence and the atom types were identical in every case measured but one,
which also occurs without *newtype*: on boxes small against the
ghost cutoff (a lattice of box 8.96 at a ghost cutoff of 4.2, and of box
17.92 at 9.5) the subcycle solver's event sequence depended on the number
of ranks, while the *ssa* sequence did not.  When that happens has not
been worked out.  Under
*mode* *metropolis* two ranks that own participants of one event decide its
acceptance from values that can differ at that level, which matters only
if the uniform draw lies within round-off of the acceptance.

A type change adds nothing to the *elog*, *rxlog* or *eqdump*.  The *rule*
column of the *rxlog* names the rule of every
event, and with the initial types it determines every new type: replaying
the *E* lines in file order gives the final types exactly.  The reaction
entropy column counts the reverse of an event only if the reverse rule
matches the types after the event and maps them back to the types before
it.  A rule that undoes the bond change but not the types is not the
reverse, and the event is counted as undefined.

In *mode* *direct* the supplied rate of a *conv* or *swap2* rule is the
final event rate of each distinct eligible transition, in inverse time, under
both solvers.  The two solvers schedule these two families together with the
others: the *ssa* solver adds them to the same sum of event rates and rebuilds
every list after each event; the subcycle solver draws a clock per
candidate, reserves both atoms of a conversion, three of an exchange and
all four of a swap for the subwindow, and includes them in the per-atom
bounds that set the subcycle count.  *conv* is not available in *mode*
*gate*, whose matched-potential argument was stated for pair events: a
conversion's two bond types are two potentials at one separation.  *swap2*
runs in *mode* *gate*: a swap stays inside that argument,
for the bond and the pair term, when the two bonds it removes and the two
it makes all lie in the gate shell of its bond type, which it takes from
the *on* rule of that type, as an *off* rule does, and only such a swap is
a candidate.  Its reverse then lies in the same shell and its acceptance is
1 in both directions.  Declared angle, dihedral or improper terms that a
swap moves are booked but not weighed, as for *on* and *off* in *gate*
mode (see *Thermodynamic consistency* below).  A
*swap2* rule in *mode* *gate* without an *on* rule of its bond type, or of
either type of a rule of two types, is refused.  A rule of two types tests
each edge against the shell of its own type.

*conv* runs in *mode* *metropolis*, under both solvers.
A conversion is proposed at its rule's rate and accepted with
:math:`\min[1, e^{-\Delta U/k_BT}]`, where :math:`\Delta U` is the bond
term of the new type less that of the old at the frozen separation, plus
the pair energy of a type change under *newtype*.  Its reverse is the
reciprocal *conv* rule, its entropy production carries
:math:`-\Delta U/k_BT`, and a rejected conversion counts in ``f_ID[4]``.
*accept* *bond* reads the same :math:`\Delta U`, which holds bond terms
only.

*swap2* runs in *mode* *metropolis*, under both solvers.
A swap is proposed at its rule's rate and accepted with
:math:`\min[1, e^{-\Delta U/k_BT}]`, as the other *metropolis* rules are.
:math:`\Delta U` is the energy change the audit books for the swap: the
four bond energies and the 1-2 pair terms of the pairs whose bonding
changes, the declared angle, dihedral and improper terms when there are
any, and with *newtype* on the rule the pair energy of the type change.
:math:`T` is the rate temperature, under *temp* *ema* or *chunk* the mean
over the four atoms.  Under *solver* *subcycle* the acceptance is decided
on every rank that owns one of the four atoms, from the same
:math:`\Delta U` (read from rank-independent separations and anchored at an
owned atom) and the same keyed uniform, so every such rank takes the same
decision, and a rejected swap is counted in ``f_ID[4]``.  Under *solver*
*ssa* the swap's event rate is :math:`k \min[1, e^{-\Delta U/k_BT}]` and nothing
is rejected.  The entropy column carries the acceptance:
:math:`\log(k_{xy}/k_{yx}) - \Delta U/k_BT` per swap.  The 1-3 and 1-4
re-weighting of the pairs around the four bonds is not part of
:math:`\Delta U`, as for every other family (see Restrictions).  LAMMPS's
:doc:`fix bond/swap <fix_bond_swap>` makes the same graph move as a
Monte Carlo step, with a different energy change and temperature.

.. _bk-modifiers:

*Local rate modifiers.*  *catalyst* T R a multiplies the rate
of a rule's candidate by (1 + a n), and *coop* R b by (1 + b m).  Both read
the set S of every atom within R of a reference bead of the candidate, less
the candidate's own beads.  The reference beads are both ends of an *on*,
*off* or *conv* candidate, the keeper of an *exch* candidate and all four
beads of a *swap2* candidate, so no count depends on the atom ids.  n is
the number of atoms of S of type T, and m the number of live managed bonds,
of any managed bond type, with at least one end in S.  A bond with both ends
in S counts once.  A bond between a bead of the candidate and an atom of S
counts.  Every atom counts, in the fix group or not, because a catalyst
need not take part in any reaction.  An atom reached through two periodic
images, or within R of two reference beads, counts once.

Every bond an event makes, breaks, moves or retypes joins two of its own
beads, which S never holds, so the candidate's own bond is never in m, and n
and m are the same before and after the event and for its reverse.  S is
fixed for a window from the frozen geometry.  n and m are live, as the
*coord* key is: the subcycle solver reads them at the start of every
subwindow, the *ssa* solver at every enumeration, so a bond formed or a type
changed inside a window changes them for the rest of it.

With both keywords the multiplier is F = (1 + a n)(1 + b m), each factor
clamped at zero by itself:
:math:`F = \max(0, 1 + a n)\,\max(0, 1 + b m)`.  It multiplies
the rate the rule supplies, Arrhenius with its Bell factor or a supplied
source, before the acceptance of *gate* or *metropolis* mode, and it is
part of the final event rate in *direct* mode.  On a rule with *pathways* it
multiplies every child, so the branch probabilities do not change.  The
reaction entropy production of an event reads the multiplier of the reverse
rule at the same S and the same state as the forward one: under the
subcycle solver that is the start of the subwindow, even when another event
of the subwindow has changed S before this one.  A negative factor is an
inhibitor, or an anti-cooperative environment for *coop*: the rate falls with
the count and reaches zero at 1 + a n = 0.  Each factor is clamped by
itself, so two negative factors never multiply to a positive F.  A candidate
at F = 0 has rate zero: it is never drawn, the *ssa* solver leaves it out of
its support, and an event whose reverse rule reads F = 0 has no reverse,
so its entropy production is undefined and counted as such.  The F column of
the logs reads 0 where it applies.  *mode* *equilibrium* takes both
keywords, on the conditions given there.  A factor of
exactly zero is never counted, so such a keyword costs nothing.

Nonzero factors cost time, most of it in the subcycle bound, which counts
the set of every candidate once per window.  On the two-dimensional benchmark
network, with both of its rules modified, the run took
1.76 times as long as without the keywords at *Nevery* 1 and 1.28 times at
*Nevery* 10, and in a profile at *Nevery* 1 the counts of the bound took
8.6 s of the 15.3 s by which the fix's share of the run grew.

The subcycle bound covers the largest multiplier the window can reach.  A
negative factor falls with its count, so the bound takes it as 1, its value
at a count of 0, whatever the count is at the window start: an inhibitor
that leaves inside the window, by a type change, releases a rate the bound
already covers.  The bound term is then still a rate times factors that do
not depend on any rate, which the live-count cut and the per-candidate r
rely on.  A positive factor is bounded at its largest count:
n over the atoms of S whose type can become T under *newtype*, and for m
the sum over the atoms of S of the most managed bonds each can carry, the
largest *maxbond* cap of the *on* rules its type reaches, or of the *exch*
rules it can attack under.  A bond with both
ends in S is counted there from each end, which makes the bound looser than
it needs to be, never too small.  An atom that an
*on* rule without a cap can bond counts as many bonds as an atom can store
(*extra/bond/per/atom*), because the bound must be the same on every rank
that owns a bead of the candidate.  A model with *coop* and no caps
therefore runs more subwindows than it needs, never wrong ones.

The counts need every atom within R of the reference beads on the ranks
that own a bead of the candidate.  Setup refuses a ghost cutoff below R
plus the skin, and in parallel below the reach of the rule plus R plus the
skin (the *gate* shell or *rc* of an *on* rule, *rc* of *exch*, twice *rc*
of *swap2*), naming the value to use.  An *off* or *conv* rule outside
*gate* mode reaches as far as its bond is stretched, so a run whose
counting atoms lie beyond a deciding rank's ghost atoms stops with an error
naming the cutoff, and setup warns in parallel.

.. _bk-persite:

*Per-site proposals.*  With *site* a rule's rate is the
attempt rate of a site, not of a candidate.  A site is an atom that picks
one of its live candidates :math:`C_s`: the *itype* end (*site i*), the *jtype*
end (*site j*) or each end (*site both*) of an *on* pair, each end of an
*off* bond (*site atom*), the keeper or the attacker of an *exch* triple
(*site keeper*, *site attacker*), and each of the four atoms of a *swap2*
quartet (*site atom*).  With *itype* equal to *jtype* the three forms of
an *on* rule coincide and both ends are sites.  A candidate that several
sites hold fires at the sum of their terms,

.. math::

   h_c = \sum_{s \ni c} k_s \, w(c \mid C_s) \, F_c ,

with :math:`k_s` the rule's rate at the site atom's own temperature under
*temp* *ema* and *temp* *chunk*, and at the uniform one otherwise, and
:math:`F_c` the candidate's *catalyst* and *coop* multiplier.  A candidate
at F = 0 is not in :math:`C_s`, so the site keeps its rate for the others,
as a Monte Carlo attempt that skips a blocked partner does.  :math:`C_s`
holds the
candidates the rule gives its rate to at that state: inside the shell or
*rc*, below the caps, with *coord* and *state* matching, and in *gate*
mode a *swap2* quartet with its four edges in the shell.  The weights sum
to 1 over :math:`C_s`.  *choose* *uniform* gives each candidate
:math:`1/|C_s|`.
*choose* *nearest* R0 gives 1 to the candidate whose separation from the
site lies nearest R0: the pair or bond length, the keeper to attacker
distance of a triple, and the distance from the site to its new partner
in a quartet.  *choose* *lowest* gives 1 to the candidate whose partner
has the lowest atom ID.  Ties go to the lower partner ID and then to the
rest of the candidate's IDs, so a choice never depends on the order in
which a rank found the candidates.  Under *nearest* a separation within
:math:`10^{-10} \max(1, R0)` of the smallest counts as equal to it, since two
separations equal in real arithmetic can differ in their last bits with the
periodic image a rank reads them around.  *lowest* is a convention for
reproducing codes that pick the first partner they find, not a physical
choice.  A site with an empty set does nothing.

The weights are live, as *coord* and the counts are.  The subcycle solver
forms them at the start of every subwindow and the *ssa* solver at every
enumeration, so a site with m candidates escapes at :math:`k_s`, where a
per-candidate rule gives :math:`m k`.  With at most one candidate per site
the per-site rule gives the per-candidate rule's events, with
:math:`k_s = k` where a pair has one site (*site i* or *site j* with
*itype* and *jtype* different) and :math:`k_s = k/2` where it has two.
Under *ssa* the events are the same.  Under subcycle they are the same only
where both forms cut the window into the same number of subwindows, since
the per-site bound of a site adds its own rate to the rate of its
candidate's *off* rule where the per-candidate bound takes the larger of
the two.  At other counts the two runs agree statistically.  The attempt of :doc:`fix bond/swap <fix_bond_swap>` is *swap2* *site*
*atom* *choose* *uniform* on atoms with one bond.  Where atoms carry
several bonds its pick is nested (a neighbour, then a bond of each), which
differs from a uniform pick among quartets and is not offered here.

The subcycle bound takes every weight as 1.  A site's set can shrink
inside a window, and its weight on the candidates left then rises to 1,
so an atom is bounded by its own rate as a site plus the rate of every
site whose candidates it can belong to.  For an *on* or *off* pair that is
the site end's rate for the other end.  For *exch* it is the rate of each
site whose triples the atom can join as keeper, departing atom or
attacker.  For *swap2* it is the rate of every site of a quartet the atom
can join, at most :math:`1 + n_{nb} + \sum n_{max}` of them, the atom,
its neighbours inside *rc* and their bonds.  With many candidates per site
that is far below the per-candidate sum.  With one candidate per site it
can be above it, since a pair's bound then adds the site's rate to that of
the *off* rule rather than taking the larger of the two, and a *swap2*
atom counts every site within two hops.

Setup refuses *site* with *path* blocks (a site with competing pathways is
not defined), *site* on an *off* rule with *bell* (a site
attempts at one rate for all of its bonds and has no single tension), a
per-site rate that reads r (a site has no single separation, and *choose*
*nearest* is how a separation enters), *mode* *equilibrium* (the weights
break the reciprocity that mode's construction rests on), *site* on
*conv*, and *choose* without *site*.  *site* and *choose* enter the
definition digest of the restart record only when given.  In parallel every
rank that holds a
candidate of a site must hold the whole set of that site, including the
pairs of two atoms it holds as ghosts.  The fix forms them from its own
binning of owned and ghost atoms at each window, and in parallel setup
requires a ghost cutoff of twice the reach of a site's set plus the
neighbor skin: the shell of an *on* rule, the bond of an *off* rule (held
at the shell of the *on* rule of its bond type), *rc* of an *exch* keeper,
twice *rc* of an *exch* attacker (its keepers lie within *rc* and their
departing atoms within *rc* of those) and twice *rc* of a *swap2* atom (the
far end of a quartet lies two edges away).  So a per-site *swap2* rule needs
a ghost cutoff of four times *rc* plus the skin in parallel.  The checks of
every window that hold the reach of the other rules hold this one too.  A
bond stretched past the cutoff from the rank that decides a candidate of
its ghost end stops the run, naming both atoms.

.. _bk-eligibility:

Rates are looked up from the table formed by all channel blocks, keyed on
(channel, atom types, per-atom integer state, current coordination number).
Blocks are tried in the order given; the first matching row supplies the
rate, so coordination-specific rows enable stepwise anti-cooperative
binding, e.g. Fe(3+) with maximum coordination 3 binding each successive
carboxylate more slowly.  Coordination is the number of managed bonds of
the atom, updated live within a window.  The *state* keys compare against a
custom integer per-atom vector named by *statevar*, created with
:doc:`fix property/atom <fix_property_atom>` (with *ghost* *yes*) and
settable with the :doc:`set <set>` command.

.. _bk-acceptance:

*Thermodynamic consistency.*  In *gate* mode (default) switching is allowed
only inside the shell [R1, R2], where the bonded potential of *btype* must
be tabulated equal to the pairwise potential, so that switching changes
neither the bond nor the pair energy.  Detailed balance then holds with an
equilibrium constant set by the rate ratio times the conformational factor
of the bonded well.  The argument covers the bond and the pair term only.
With angle, dihedral or improper types declared, an event in *gate* mode
adds or removes terms whose energy is booked in :math:`\Delta U` and in the
audit but not weighed, since every gate event is accepted, so *gate* mode
does not sample the Boltzmann weight of the term energy.  Setup warns once
when a *gate* rule declares such a type.  The
*off* channel inherits the shell of the *on* channel with the same bond
type.  Outside *gate* and *equilibrium* mode an *on* rule may still give
its range as *gate* R1 R2 instead of *rc* RC (a rule given both uses the
shell): formation is then proposed only inside the shell, and the *off*
rule of that bond type does not inherit it.  In *metropolis* mode
association events are proposed inside *rc* (or that shell) and
accepted with probability :math:`\min[1, e^{-\Delta U / k_B T}]`.  For a
reciprocal pair of transitions at a common temperature, with
:math:`\Delta U` correctly evaluated, the accepted event rates then satisfy
:math:`h_{xy}/h_{yx} = (k_{xy}/k_{yx})\,e^{-\Delta U/k_B T}`.  That is a
statement about one pair of transitions.  It is not by itself a guarantee
of configurational equilibrium for an arbitrary network of rules, whose
stationary distribution follows from its full generator.  Dissociation is
proposed at any separation, so that a bond
stretched beyond *rc* can still break; the reverse move is then not
available at that separation, and the realized equilibrium constant
matches the two-state prediction only when the Boltzmann weight of the
bonded state beyond *rc* is negligible (stiff bonds or generous *rc*).
These equilibrium statements refer to the continuous-time limit of the
scheme: at a finite subcycle cap the one-event-per-atom truncation
perturbs stationary ratios at first order in the subwindow length
whenever opposing rates differ (see the *ratecap* discussion above), and
a Bell factor on dissociation alone defines a driven kinetic model rather
than a canonical sampler.  In both modes the fix accumulates the potential energy injected
or removed by its events and exposes it as its scalar output; in a matched
gate-mode setup without declared terms this audit stays exactly zero, and
with them it is the energy of the terms the events added and removed.

.. note::

   Topology events also switch the 1-2 special exclusion of the affected
   pair on or off instantaneously.  If the 1-2 lj weight is 0 and the pair
   potential has a strong core (e.g. WCA), removing a bond releases the
   partner *at contact* with the full core interaction suddenly active:
   the audit books the resulting :math:`\Delta U` correctly, but the
   integrator cannot resolve the impulsive force and total energy is not
   conserved numerically (in NVE the injected energy can cascade).  For
   models whose events fire at separations where the excluded pair term
   is large, use ``special_bonds lj 1.0 1.0 1.0`` (bonded pairs then also
   feel the pair potential and events change no exclusions), soften the
   core, or restrict events to a gate shell where the pair term is small.

.. _bk-sources:

*Supplied rate sources.*  Instead of the Arrhenius fields, a rule or a named
pathway may take its rate from a deterministic expression or a
one-dimensional table of the rate temperature *T*, the prescribed pressure
control *p*, or the protocol time *t*.  A *barrier* source supplies an
effective activation barrier *B* against the declared prefactor, giving
:math:`\log k = \log A + n \log T - B/k_B T`; a *rate* source supplies *k*
itself and a *lograte* source supplies :math:`\log k`.  Expressions are
compiled once at setup and are then read-only: they cannot see positions,
per-atom pressure or any live compute, so a window's rate is a pure
function of its three frozen inputs and every rank computes it identically
with no communication.  The one exception is the global counts below.

*B* is an effective barrier against a declared prefactor.  It is not a
physical activation Gibbs energy, it is not :math:`\Delta U`, and it never
enters the force field or the energy audit.  A different prefactor is
written into a *rate* or *lograte* expression instead.  Rates are **per
eligible candidate**: a bulk second-order rate constant needs an explicit
mapping to that convention, which this fix does not apply for you.

.. _bk-counts:

*Live counts.*  The expression of a rule's or a pathway's rate
source may read three global integers.  A *temp* *protocol* or *press*
expression is evaluated once per window without them and refuses them at
the fix command.  The three are:

* ``nbK``, the number of managed bonds of bond type *K* now, e.g. ``nb1``.
  A type that no rule manages is refused at the fix command, since its
  count never changes and can be written as a number.
* ``ncQ``, the number of candidates of rule *Q* now, with the rules
  numbered from 0 in command order as in the vector and the *rxlog*.
* ``nc``, the number of candidates of the rule the expression belongs to.

A candidate of a rule is one that the rule would give its rate to at that
state, whatever the rate: the row that matches first, with its shell, caps,
coordination and state, exactly as the :ref:`residence diagnostic
<residence>` lists it.  An *off* candidate is a live bond of its first
matching row, inside the shell in *gate* and *equilibrium* mode.  A *conv*
candidate is every live bond of its source type.  An *exch* candidate is a
triple whose A-B bond is still there with its type and whose C is still
free, and a *swap2* candidate is a quartet of the current build.  A pair
whose rates are all zero, explicitly or by underflow, is a candidate too,
under both solvers: the subcycle solver never draws it, and the count reads
it all the same.  A rule with named pathways counts each candidate once.  Every candidate is counted once
over all ranks, by the owner of its smallest atom id, so every rank reads
the same value.

The counts are live.  Under *ssa* they are read at every enumeration,
before any event rate of a counting rule is formed, which makes a per-move
scheme exact: Karmakar's deletion of a random crosslink at M moves per time
unit with probability P is ``off btype 1 rate expr "M*P/nb1"``, and a
global per-move scheme over any rule's candidates is ``rate expr "M/nc"``.
Under *subcycle* they are read at the start of every subwindow, and the
rates of that subwindow are frozen there, as every subcycle rate is.

*A per-bond rate.*  A paper that gives an exchange time per bond,
:math:`\tau`, each bond exchanging once per :math:`\tau` on average, is
written in the per-candidate convention of this fix by matching the total
rate.  A *swap2* event moves two bonds, so with :math:`N_b` bonds of the
type and :math:`N_c` candidates the per-candidate rate is
:math:`k = N_b / (2 \tau N_c)`; an *exch* event moves one, so
:math:`k = N_b / (\tau N_c)`; an *off* candidate is a bond, so
:math:`k = 1/\tau`.  The counts can be read live, which keeps the
per-bond rate exact as the candidates change while the rule has a
candidate: ``swap2 btype 2 rc 1.05 rate expr "nb2/(2*183*nc)"`` for
:math:`\tau = 183`.  Or they can be measured in a short run and written as
a number: the candidates of rule *r* at the last window start are the
vector element ``f_ID[11+Nslot+4r]`` (with the residence diagnostic on) and
the bonds of type *K* the element ``f_ID[10+Nslot+4Nrule+K]``.  A number is
cheaper, a live count exact while a candidate exists.  When the rule has no
candidate nothing fires, and the per-bond rate falls short by the share of
time without one.  In a dilute WCA dimer gas a *swap2* rule had no
candidate at 20 % of the window starts, and the realized per-bond rate was
18 % low under *ssa* and 22 % under *subcycle*.  A rate measured from the residence element has the same
limit, since the mean count it gives includes those times.

A rate that reads a count can rise by a large factor inside a window, for
example 1/nb1 as the last bonds go.  A bound built at the window start
would not see that, so the subcycle solver builds the window bound with
each counting rule at its last known rate :math:`\hat g` (1 on the first
window) and then cuts every subwindow to the bound at the rates of its
start.  With :math:`\rho = \max(1, \max_s g_s/\hat g_s)` over the counting
rules, and :math:`\hat K_c` the window bound of the counting rules alone,
the subwindow is at most

.. math::

   D_{\rm sub} = D \Big/ \Big\lceil \big(\hat K + (\rho - 1)\,\hat K_c\big) D / {\rm cap} \Big\rceil

long, cut to the time left in the window.  The proof is three lines.
Every term of the bound is a sum or a maximum of rates times factors that
do not depend on them, so the bound :math:`K` is monotone and subadditive
in the rates, and positively homogeneous.  With the rates that read no
count :math:`r_n` and the counting rates :math:`r_c` at most
:math:`\rho` times their values at :math:`\hat g`,

.. math::

   K(r_n + \rho\, r_c) \le K(r_n + r_c) + (\rho - 1)\, K(r_c) = \hat K + (\rho - 1)\, \hat K_c .

The first step is subadditivity and homogeneity, and monotonicity covers
rates below their bound.  :math:`\hat K_c` is the same bound with every
rate that reads no count set to zero, computed by a second pass over the
candidates.  A bound term that is not monotone or not subadditive in the
rates would break this.  Without counting rules the subwindows are the
fixed :math:`D/N_{sub}`, and nothing in this section is
computed.
With them the number of subwindows varies from window to window,
``f_ID[5]`` and ``f_ID[6]`` count the ones actually run, and the bound of
the counting rules costs a second pass over the candidates at every window.

A counting rule is evaluated only while it has at least one candidate, so
``M/nb1`` with no type-1 bond left, or ``M/nc`` with no candidate, is never
an infinite rate. :math:`\hat g` keeps its last finite value.  An
expression that divides by another count while that count is zero, and has
candidates of its own, stops the run with an error that names the
expression and every count at that state.

In the entropy column the reverse of an event reads the bond counts at the
start of its subwindow, changed by this event alone: nbK plus one for the
type an *on* event makes, minus one for the type an *off* event breaks,
both for a *conv*, and unchanged for *exch* and *swap2*.  In a subwindow
with several events that is not the state after the event, and it matches
the forward rate, which is frozen at the same start.  The candidates after
an event are not known without a new enumeration, so an event whose
reverse rate reads ncQ or nc is undefined and counted in
``f_ID[10+Nslot]``.  This is the subcycle solver.  Under *ssa* the column
is defined only in *mode* *equilibrium*, and that
mode refuses supplied rates, so a reverse that reads a count exists only
under *subcycle*.

The counts are not in the restart record, since they are read from the
topology.  :math:`\hat g` is, when an expression reads a count: the record
then carries it for every counting rule and pathway after its
eight fields, and the definition digest carries which of them count.  A
definition matching the digest therefore knows from its own expressions
that the field is there, and the first window after a restart builds its
bound at the rates the last window ended with, so the run continues byte
for byte.

The end types of the *exch* departing and keeper maps (see
*newtype*) are in the record when the definition has a *departing* map,
or a *keeper* map on an *exch* rule without *keeper*: after every other
field, their state (not yet formed, narrowed, or every atom type), the
numbers of bond and atom types, and the table.  The digest then carries a
token for them.

.. _bk-r:

*The pair separation r, and the bond-only acceptance.*  A
rate expression of an *on*, *off* or *conv* rule, or of a named pathway,
may read ``r``, the separation of the candidate pair at the frozen
geometry of the window, in distance units.  A rate per candidate can then
follow the pair distance, for example
``off btype 1 rate expr "k0*exp(-(r-1)/0.02)"``.  An *exch* or *swap2*
rule refuses ``r``, since its event has two or four distances.  An
expression that reads both ``r`` and a live count is refused, and so is
``r`` in a *temp* *protocol* or *press* expression, which has no pair.

A candidate's r is fixed for the window, so its rate at that r is its own
term of the subcycle bound, as a Bell tension is: the bound evaluates each
candidate at its own r, and no rescaling is needed.  A bond made inside the
window breaks at the rate of its frozen r.  Every pair the solvers can bond
in a window is in the frozen support with its window-start separation,
including the product pairs of *exch* (keeper and attacker) and of *swap2*
(the two created edges), at their window-start separations.  A slot
that reads ``r`` is evaluated per candidate, and only an input that reads
``r`` pays for that.

The Metropolis test takes dU from the whole change of the event: the bond
terms, the switch of the 1-2 pair term that ``special_bonds`` sets, and
with *newtype* or declared terms their energy.  ``accept bond`` takes it
from the bond terms of the bonds made and broken alone, as in a Monte
Carlo scheme that removes the partners' pair term in the MD
(``special_bonds lj 0``) but accepts on the bond energy only.  **Such an
acceptance no longer samples the Boltzmann weight of the MD's own
energy.**  The stationary bonded fraction of an isolated pair is then
:math:`k_{on}/k_{off}\,e^{-E_b/k_BT}`, not
:math:`k_{on}/k_{off}\,e^{-(E_b + \Delta E_{pair})/k_BT}`.  It is a
reproduction option, refused with *newtype* and with declared term types,
whose energy belongs to the MD as much as the pair switch does.  The dU
column of the *elog* and the *rxlog* and the energy audit keep the whole
change, the accepted event rate columns carry the acceptance used, the
entropy column reads :math:`-E_b/k_BT`, and the *rxlog* ``M`` line ends
with ``accept bond``.  The keyword enters the restart digest only when it
is ``bond``.

``mtemp ID`` takes the temperature of the Metropolis
acceptance from a *compute temp*, read once per window at its start, as
:doc:`fix bond/swap <fix_bond_swap>` takes its temperature from a compute.
It is a reproduction option, not a default: the rate temperature stays
that of *temp*, so a model reads two temperatures, the prescribed one in
its rates and the instantaneous kinetic temperature of a group in its
acceptance.  The proposal rates do not read it and the acceptance is at
most 1, so the subcycle bound does not change.  The entropy column reads
the acceptance's temperature, :math:`-\Delta U/k_B T_{\rm acc}`.  A
compute value that is zero, negative or not finite at a window start stops
the run, naming the compute.  ``mtemp`` is refused outside *mode*
*metropolis*, where nothing reads it, and in *mode* *equilibrium*, whose
event rates come from one target at one temperature.  The restart digest takes
``mtemp`` and the compute ID only when it is set, and the *rxlog* ``M``
line ends with them.  Under ``mtemp`` the acceptance temperature is the
compute's MPI sum, whose order depends on the number of ranks, so across
rank counts it can differ in its last digits, and an acceptance at that
margin can differ, as the MD's own force sums already make a moving system
differ.  In frozen pairs run on 1, 2 and 4 ranks the entropy column
differed by :math:`5\times 10^{-16}` relative, within the test's
tolerance of :math:`10^{-12}`, and the events were the same.

.. _bk-orient:

*The orientation gate.*  A directional bond, a hydrogen
bond say, forms only when each partner faces the other.  ``director T
bisector BT`` gives every atom of type T a direction, the sum over its
bonds of type BT of the unit vectors from the partner to the atom, and
``director T dipole`` gives it the atom's dipole moment.  BT must be a
bond type the fix does not manage, so that a director depends on the
positions alone, and ``dipole`` needs an atom style with a dipole moment,
from the DIPOLE package.  A chain end with one bond of type BT points away
from its one neighbour.  A bisector shorter than 0.1 times its bond count
has no direction, as when two neighbours sit on opposite sides, and an
atom of a bisector type with no bond of type BT stops the run, naming it.

``orient THI THJ`` on an *on* rule gives the *itype* end the angle THI and
the *jtype* end THJ, in degrees, each in (0, 180] or ``none``.  With
:math:`u` the unit vector from the *itype* atom to the *jtype* atom, the
pair is eligible when it lies in the distance shell and

.. math::

   n_i \cdot u \ge \cos(\theta_I)\,|n_i| \quad\textrm{and}\quad
   n_j \cdot (-u) \ge \cos(\theta_J)\,|n_j|

An end without a direction is inside no cone.  **An end's cone is chosen
by its atom type**: the *on* rules of one bond type must give an atom type
one angle, ``none`` included, and a type they do not name has no angular
condition.  An *on* rule of that bond type without *orient* names its two
types ``none``, so one *on* rule that gates a type and another that leaves
it free under the same bond type are refused.
Every test of the shell reads the same cones.  In *gate* and
*equilibrium* mode the *off* rule of the bond type, which takes its shell
from the *on* rule, takes the cones too, and in *gate* mode a *swap2* rule
tests each end of each of its four edges against the cone of that end's
type.  In *metropolis* and *direct* mode an *off* rule is proposed at any
separation and any orientation.  *orient* written on another kind of rule
is refused.

The directors are computed once per window, at the frozen geometry, by the
rank that owns each atom, and sent to the ghost atoms, so a pair's gate
result does not change inside the window.  A bead that changes type inside
the window (*newtype*) takes the cone of its new type.  A type that the
*newtype* map of an *on* rule, or of a *conv* rule into or out of the bond
type, makes from a type with a cone takes that cone, so a bonded end keeps
the cone of the free type it came from and the *off* rule tests it.  Two
types with different angles that a map turns into one type are refused.  Every type a bead
can reach must therefore declare the same director as the type it starts
from, in both directions: a type without a director that can become a
type with one is refused too.  Under *newtype* the subcycle bound tests the
distance alone.

In *gate* and *equilibrium* mode a bond turned out of its cone cannot
break until it turns back, and setup warns.  With about a tenth of the
orientations inside two 60 degree cones, lifetimes can be several times
those without *orient*.  The gate has no energy.  It decides which pairs
may form, and a formed bond held by a harmonic bond alone rotates freely.
A bond that stays aligned needs an angle term on the managed bond (see
:ref:`Angle, dihedral and improper terms <bk-terms>`).  With a bisector
director and two backbone neighbours X at the backbone angle
:math:`\alpha`, a partner on the bisector makes the angle
:math:`180^\circ - \alpha/2` with each X, and a partner at the edge of a
cone of half-angle THI makes an angle within THI of it, so a harmonic
angle X-i-j with that equilibrium value holds the bond near the bisector.
*gate* mode books declared terms without weighing them, so such a term
gives a directional preference only in *metropolis* and *equilibrium*
mode.  In *gate* mode the cone is the only directional element.

``cos_i`` and ``cos_j`` are read by the rate expressions of *on*, *off*
and *conv* rules, as ``r`` is: the cosines at the two ends,
:math:`n_i \cdot u / |n_i|` and :math:`n_j \cdot (-u) / |n_j|`, at the
frozen geometry.  A smooth angular factor, ``rate expr
"k0*max(0,cos_i)^2"`` say, can stand beside the cone or replace it.  On an
*on* rule i is the *itype* end.  On *off* and *conv* i is the end whose
type is the *itype* of the *on* rule of the bond type that matches the
bond's two types.  Where no rule tells the ends apart, because *itype*
equals *jtype*, the bond type has no *on* rule, or both ends have one
type, the expression must be symmetric in ``cos_i`` and ``cos_j`` by
construction.  Setup samples it, on a grid of step 0.01 and at 64 further
points at irrational offsets, and refuses an expression that differs at a
sample where it can see the case, and a bond met during the run stops it,
naming the bond.  A sample cannot prove symmetry, so an expression
asymmetric only between the samples passes setup and is then read with the
smaller atom ID as *i*.  An end with no director is refused where a rule names its
type, and stops the run at the bond otherwise.  A weak bisector reads 0
in an expression, no preferred direction, and the end of the run says how
many evaluations did so.  ``cos_i`` and ``cos_j`` take every refusal of
``r``: *exch* and *swap2*, live counts, *site*, and the *temp* *protocol*
and *press* controls.  Each candidate's rate at its own cosines is its own
term of the subcycle bound.  Under *newtype*, where a type change can swap
which end is i, the bound takes the larger of the two orders.

The *rxlog* ``S`` line of an *on* rule ends with ``orient THI THJ``, and
after the control lines one ``S -1 - director T bisector BT`` or ``S -1 -
director T dipole`` line names each declared director.  The directors and
the angles enter the restart digest only when set.

.. _bk-bonded-attacker:

*A bonded attacker.*  ``exch ... maxbond MC`` admits an
attacker that already carries managed bonds, fewer than MC of them, of any
type this fix manages.  The attacker keeps every bond it has: the event
removes *A*--*B* and makes *A*--*C*, nothing else, so *A* keeps its degree,
*B* loses one bond and *C* gains one.  That is a ligand hopping between
metal centres that already hold other ligands, the ligand being the keeper
*A*.  A transfer in which *C* also leaves an old partner is an *exch* event
followed by an *off* event, and needs no keyword.  An attacker already
bonded to *A* is no candidate, and one bonded to *B* is (*A*--*B*--*C*
becomes *A*--*C*--*B*).  The angle, dihedral and improper terms through the
new bond include those through *C*'s other bonds, by the rule of
:ref:`declared terms <bk-terms>`.  *maxbond 0* is refused: the cap must be
finite, and 0 means unlimited only on *on* rules.  An MC above every *on*
cap of the attacker's type is accepted with a warning outside *mode*
*equilibrium*: exchanges can then give an atom valences formation cannot.
The subcycle bound counts an atom as able to carry up to the largest MC of
the *exch* rules it can attack under, above its *on* caps, and so does the
bound of a *coop* modifier.  The live count *ncQ* of an *exch* rule counts
the attackers below its cap.  The *rxlog* ``S`` line of an *exch* rule ends
with ``maxbond MC`` when given, and MC enters the restart digest only then.

.. _bk-self:

*The old partner in the draw.*  ``exch ... site keeper
choose uniform self`` puts the keeper's departing partners into its draw
as null outcomes.  A keeper s attempts at :math:`k_s` and draws uniformly
among its live triples and :math:`n_0` null entries, so every triple
weighs

.. math::

   w(c \mid C_s) = \frac{1}{|C_s| + n_0} ,

and a null draw re-forms the bond the attempt broke, which changes nothing
and is not an event.  A departing atom *B* of the keeper is one null entry
when a triple (s, *B*, *C*) of the rule is live for some *C*, so *B* lies
in the zone, and *B* would be an attacker of the rule once released: of
type *ktype*, and carrying fewer than MC managed bonds without its bond to
s (MC 1 without ``maxbond``, a free attacker).  A keeper of several bonds
of the rule has one null entry per such partner: the draw is then over
pairs of a departing atom and a new partner, the new partner being a free
attacker or that departing atom itself.  The keeper escapes at
:math:`k_s |C_s| / (|C_s| + n_0)`.  This is the literal reading of a Monte
Carlo move that breaks a bond and then draws the new partner among the
free candidates in range with the old one still among them, so that a
share of the moves re-forms the same bond (Wu et al. 2019).
Without *self* the departing atom is never in the draw.

``exch ... rmin R0`` makes the zone of a triple the shell
:math:`R0 \le r \le rc` on both separations, keeper to departing atom and
keeper to attacker, as *rc* applies to both.  Applying it to both keeps the
support of an exchange and of its reverse the same set.  With *self* the
null entries are inside the shell by construction, since a departing atom
outside it has no live triple.  The bound, the candidate closure and the
reach read *rc* alone, which can only over-count.

*self* is refused with *site attacker* (an attacker has no departing
partner of its own), with *choose nearest* and *choose lowest* (one member
takes the whole weight), on any rule but *exch*, with *catalyst* or *coop*
(a null entry has no multiplier) and with *newtype* (a released atom would
change type, which the null outcome does not do).  *rmin* is refused in
*mode* *equilibrium*.  The subcycle bound takes every weight as 1, which
covers these weights.  Both keywords enter the restart digest
only when given, and the *rxlog* ``S`` line of the rule ends with
``rmin R0`` and ``self`` where set.  An exchange with a per-site rule is
undefined in the entropy column.

The move of Wu et al. 2019 on their bipartite network (star tips of type 2
keep the bond, free linear tips of type 3 attack, bond type 2, one attempt
per star tip at :math:`12.5\,e^{-E_a/kT}`, the shell 0.87 to 1.14):

.. code-block:: LAMMPS

   fix rx all bond/kinetic 20 rngseed 7934 temp target 0.6 mode direct ratecap 0.1 &
       exch btype 2 ktype 3 rc 1.14 rmin 0.87 keeper 2 site keeper choose uniform self &
       A 12.5 n 0 Ea 2.0

.. _bk-tables:

A table is text, read and validated once:

.. code-block:: text

   # a comment
   axis      T        # T, p or t
   ordinate  rate     # barrier, rate, lograte, temperature or pressure
   units     lj       # must match the run's unit style
   0.8   0.041
   1.0   0.135
   1.3   0.273

At least two rows, strictly increasing axis, all values finite; a *rate*
ordinate rejects negative entries and admits explicit zeros.  Each header
line takes exactly one value and may appear once.  A data line that is not
exactly two numbers is an error naming its line number, not a row to drop
quietly: a dropped row changes the interpolated curve and says nothing.  Interpolation
is piecewise linear **in the declared ordinate**, so a *lograte* table
interpolates :math:`\log k` and a *rate* table interpolates *k*.  Endpoints
are exact and a query outside the tabulated range is an error: there is no
extrapolation and no silent clamping.  The file's content hash is recorded
with its rule and pathway identity in the *rxlog* and in the restart record.
Multidimensional tables are deferred; an expression may use several inputs.

.. _bk-controls:

*Prescribed controls and protocol time.*  *temp* *protocol* and *press* set
uniform, prescribed *T(t)* and *p(t)*.  A rate-temperature protocol **is not
a thermostat**: it moves the rates only, and an input that also heats the MD
system must say how the two are coordinated.  The invocation at step *S*
represents the reaction interval of length :math:`D = N_{every}\Delta t`
that STARTS at

.. math::

   t_{\rm start} = t_{\rm accum} + (S - S_{\rm accum})\,\Delta t - D

where :math:`t_{\rm accum}` is the accumulated simulation time that LAMMPS
carries across restarts, so the intervals tile with no gap and no overlap,
and the first begins at the run's start (or, for a fix created later, at the
accumulated time it is created at).  A boundary restart continues the
schedule.  A :doc:`reset_timestep <reset_timestep>` while a time-dependent
source is active would replay or skip part of the protocol, so it is refused:
the fix records where the last interval started and requires the next one to
begin exactly one window later.
*T*, *p* and every supplied source value are evaluated once per window at
:math:`t_{\rm start}` and held fixed for that window.  The **geometry** is
a different sample: the fix reads the configuration at step *S*, that is
at the END of the same interval.  Positions are therefore taken at
:math:`t_{\rm start} + D` while the prescribed controls are taken at
:math:`t_{\rm start}`.  Both are approximations of the same kind and both
shrink as *Nevery* is shortened.  Topology,
coordination, eligibility and the event :math:`\Delta U` stay live and are
refreshed after every event.  The within-window SSA offset *s* is
an ordering coordinate inside the frozen interval, not physical time.
Because *Nevery* and the timestep define the interval, changing either while
a time-dependent source is active is refused rather than silently computing
time as step times dt.  Under this piecewise-frozen model the
*ssa* solver remains exact; it is **not** exact for the original
continuously varying protocol, and shortening *Nevery* is what controls that
separate error.

.. _bk-pathways:

*Direct-rate mode.*  In *gate* and *metropolis* mode a supplied rate is the
input **proposal** rate *k*, and the accepted event rate is still
:math:`h = k\,a` with *a* equal to one, or to
:math:`\min[1, e^{-\Delta U/k_B T}]`.  In *direct* mode the supplied rate,
including one derived from *B*, IS the final event rate: clocks and pathway
marks are drawn from it and there is no second decision.  :math:`\Delta U`
is still computed and recorded through the audit, so the energy
consequence of a run stays visible, and the narrow *ssa* energy domain below
applies to *direct* mode under **both** solvers so that the mode widens
no force-field claim.  Arbitrary supplied forward and reverse rates need not
satisfy detailed balance: *direct* mode makes no equilibrium, chemical work
or entropy production claim.  Proposal rates and final event rates are never
mixed inside one fix, and the mode is named on the *rxlog*'s ``M`` line.

.. _bk-equilibrium:

*Equilibrium-consistent reaction generator.*  In every other mode the rates
of the families are independent inputs, and nothing enforces that the
stationary distribution they produce is the equilibrium of a stated
free-energy model.  Those modes can represent a specified equilibrium when
the rates are chosen consistently with it; what they do not do is derive
or check that consistency.

*mode* *equilibrium* automates that restricted construction.  The user
supplies the thermodynamics, as one offset per managed bond type, and the
kinetics, as one attempt scale; every accepted event rate is then derived.
Define

.. math::

   \Phi(q, G) = U(q, G) + \sum_b g_b\, N_b(G),

with :math:`U` the mechanical potential energy of the supported model,
:math:`N_b` the number of managed bonds of type *b* and :math:`g_b` a
constant offset per bond of that type (negative favours bonding; *g0* names
the single one when one type is managed, *gb* names each otherwise).  For
every enabled move :math:`x \to y` at the SAME coordinates, with
:math:`\Delta\Phi = \Phi_y - \Phi_x`, the fix sets

.. math::

   \log h_{xy} = \log \nu + \min(0, -\Delta\Phi/k_B T),

so that :math:`\log h_{xy} - \log h_{yx} = -\Delta\Phi/k_B T` exactly for
every reciprocal pair.  These are the accepted event rates handed to the
solver; no further acceptance factor is applied.  The reaction generator
therefore leaves :math:`\exp(-\Phi/k_B T)` stationary at frozen
coordinates, with zero net probability current on every reciprocal edge.
The increment of each family is

.. list-table::
   :header-rows: 1
   :widths: 28 40 32

   * - move
     - mechanical part :math:`\Delta U`
     - offset part
   * - *on* of type *b*
     - bond term plus the direct 1-2 pair term of the new edge
     - :math:`+g_b`
   * - *off* of type *b*
     - minus that
     - :math:`-g_b`
   * - *conv* from *b1* to *b2*
     - :math:`U_{\rm bond}(b_2, r) - U_{\rm bond}(b_1, r)` of the same pair
     - :math:`g_{b_2} - g_{b_1}`
   * - *exch* of type *b*
     - :math:`e(A\!-\!C) - e(A\!-\!B)`
     - 0
   * - *swap2* of type *b*
     - :math:`e(A\!-\!C) + e(B\!-\!D) - e(A\!-\!B) - e(C\!-\!D)`
     - 0

With *gcount* the *on*, *off* and *exch* rows gain count
terms, given under :ref:`Offsets that depend on the bond count
<bk-gcount>`.

:math:`\nu` and the offsets do different jobs and are worth separating.
The offsets fix the RATIOS of reciprocal event rates and hence the equilibrium
weights; because the uphill event rate is :math:`\nu\,e^{-|\Delta\Phi|/k_B
T}`, changing an offset generally changes the relaxation rates as well.
:math:`\nu` fixes the common SCALE: multiplying it by ten multiplies every
event rate by ten, rescaling the whole frozen reaction generator and leaving
the stationary weights untouched.  The separation is one-way.

The identity above is proved in log space, and the solver draws in linear
arithmetic.  The fix therefore evaluates both directions of every
enumerated move when it enumerates it and stops with an error, naming the
move, the rule, :math:`\Delta\Phi/k_B T` and both log event rates, if either
linear event rate lies below ``DBL_MIN`` (about :math:`2.2\times 10^{-308}`,
the smallest normal double).  The check does not depend on whether the
reverse state is ever visited.  Subnormal values are representable but
carry fewer mantissa bits and are excluded as a precision restriction;
the message says so, and it is not a claim that such a rate is zero.  The
usual cause is a gate shell whose inner edge lets a bonded pair reach a
separation where the unbonded pair energy is huge: with the inner edge at
0.6 a bonded LJ pair reached r = 0.63, where the unbonded energy is 876
:math:`k_B T`, so its dissociation needed an event rate of :math:`e^{-876}`.  The
remedy there is to raise the inner edge of the shell, which the message
names besides reducing the offsets or the energy scale or raising *T*.  In the
other modes an event rate whose linear value is
zero is not drawn.

*Domain.*  The construction is proved for admissible graphs and reciprocal
moves, and the fix refuses at setup, with a specific message, anything
outside the domain in which that holds:

* *solver* *ssa*, *temp* *target*, and the *ssa* energy domain below; no
  *pathways*, *coord*, *state*, *statevar* or *bell*; no rate on any rule;
  one *nu*.  A count-dependent weight is written with *gcount*.
* exactly one *on* rule and one *off* rule, on the same type (the formation
  type), with a *gate* shell on the *on* rule; at most one other managed
  type, reachable only by conversion, so at most two managed types; *conv*
  rules in reciprocal pairs (*B1 to B2* needs *B2 to B1*); an offset for
  every managed type.
* one unordered reactive atom-type pair, the *itype*/*jtype* of the *on*
  rule; every *exch* rule's *ktype* is one of the two, and an *exch* rule
  that names a *keeper* must make that pair, meaning {*keeper*, *ktype*}
  is the reactive pair, or its reverse could not be admitted; a *swap2*
  rule is restricted to the pair (its *itype*/*jtype* default to it and
  must equal it if given).
* with any *conv*, *exch*, *swap2* or *newtype*, or two managed types (the
  **extended domain**), the *on* rule carries *maxbond 1 1*, so that a site
  holds at most one managed bond across both types, and the initial bond
  graph is admissible: every managed bond joins atoms of the reactive pair
  and no site carries two.  Other caps are admitted with
  *exch* rules alone (no *conv*, no *swap2*) on one managed bond type, when
  every *exch* rule's *maxbond* MC equals the *on* cap of its *ktype* end:
  the admissible graphs are then those within the caps, closed under *on*,
  *off* and *exch*, and every move has its reverse.  In every case an *exch*
  rule's MC must equal the *on* cap of its *ktype* end, which with *maxbond
  1 1* is MC 1.  An inadmissible initial graph is refused at
  setup.  The on/off-only domain keeps its wider caps.

.. _bk-gcount:

*Offsets that depend on the bond count.*  ``gcount T d1 ...
dm`` adds :math:`d_k` to :math:`\Phi` for the k-th managed bond of an atom
of type T, on top of the offset of its bond type:

.. math::

   \Phi(q, G) = U(q, G) + \sum_b g_b\, N_b(G) + \sum_i \sum_{k=1}^{n_i(G)} d_{t_i, k},

with :math:`n_i` the managed bonds of atom *i*, counted as *maxbond* counts
them.  A type without *gcount* has every :math:`d_k = 0`.  T must be the
*itype* or the *jtype* of the *on* rule, and m
the *on* cap of that end, which must be finite.  The offset part of each
move becomes, with the counts :math:`c` before the move,

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - move
     - offset part
   * - *on* of type *b*, atoms *i*, *j*
     - :math:`g_b + d_{t_i}(c_i + 1) + d_{t_j}(c_j + 1)`
   * - *off* of type *b*
     - :math:`-[g_b + d_{t_i}(c_i) + d_{t_j}(c_j)]`
   * - *exch*, *A*--*B* + *C* to *A*--*C* + *B*
     - :math:`d_{t_C}(c_C + 1) - d_{t_B}(c_B)`
   * - *conv*, *swap2*
     - as above: no count changes

The reverse of each row is minus the row read after the move, so
:math:`\Delta\Phi_{yx} = -\Delta\Phi_{xy}` term by term and the
construction holds unchanged.  An offset per rule keyed on the counts of
both ends would define a state function only when it splits into a part
per end, which is what *gcount* writes, so *coord* stays refused and the
mode keeps one *on* and one *off* rule.  *gcount* is refused outside
*mode* *equilibrium*, on any other type, with a number of values other than
the cap, with an unlimited cap, twice for one type, and with *newtype*
(the mode then keeps one managed bond per site, where a count offset only
shifts *g0*).  An atom of a type with *gcount* that starts above the cap,
where its table ends, is refused at setup.  The volume route of
``tools/dynbond/calibrate_gb.py`` refuses a definition with *gcount*, since
a dilute pair carries the first-bond offsets of both ends on top of
:math:`g_b`.  The shift route stays exact.  *gcount* enters the restart digest only when given, and the
*rxlog* ``S`` lines name it.

A two-step chemistry on one bond type is the case it is for.  In the
linker model of Lei et al. 2020 a site (type 2, one bond) attaches a free
linker (type 3, two bonds) with weight D per bond, and a dangling linker
bridges to a second site with weight 2 D.  With *g0* at the bridging value,
:math:`e^{-g_0/k_B T} = 2D`, the first bond of a linker is one
:math:`k_B T \ln 2` up (here :math:`k_B T = 1`):

.. code-block:: LAMMPS

   fix rx all bond/kinetic 40 rngseed 12345 temp target 1.0 solver ssa &
       mode equilibrium g0 -4.5428859 nu 18.7923145 gcount 3 0.69314718 0.0 &
       on btype 2 itype 2 jtype 3 gate 0.5 1.5195813 maxbond 1 2 &
       off btype 2

A dangling linker then weighs D and a bridge :math:`2D^2`, each times the
Boltzmann factors of its bonds, with every free linker reactive.

*Terms, type change and modifiers.*  Declared angle,
dihedral and improper terms (:ref:`declared terms <bk-terms>`) enter :math:`\Phi`.  The terms
on managed bonds are a function of the graph, so :math:`U` is too, and an
event and its reverse book the terms they add and remove key by key with
opposite signs, so the terms' share of :math:`\Delta\Phi` is antisymmetric
exactly.  A *conv* between differently declared types retypes the terms
through its bond in the same way.  The bond and pair share is
exact for *on*, *off*, *conv* and *exch*, each formed as one difference,
and to rounding of a four-term sum for *swap2* (a *swap2* and its reverse
agreed to 8e-17 in a test, none bitwise).

*newtype* is taken when the atom types are a function of the bond graph.  A
reactive site has its free type, the *itype* or *jtype* of the *on* rule,
and one bound type per managed bond type: the *on* map's image for the
formation type, and its image under the *conv* map for the other.  Setup
checks that every rule's map is the change its move makes, and refuses
the run otherwise, naming the rule:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - rule
     - its map
   * - *on* and *off* of type *b*
     - free to bound(*b*), and back
   * - *conv* *b1* to *b2*, and back
     - bound(*b1*) to bound(*b2*), and back
   * - *exch* of type *b*
     - *departing* to its free type, *attacker* to bound(*b*), no *keeper*
       map (a *keeper* is named by its bound type)
   * - *swap2* of type *b*
     - none; its *itype*/*jtype* default to, and must be, the bound types of
       *b*

The free and bound types of the two sites must all differ, except a type a
map leaves unchanged.  No new input is needed: a free energy of the
retyping is per bond, so the offset :math:`g_b` absorbs it.  *newtype*
places the model in the extended domain, and the initial graph must follow
the table, a bonded site of its bond type's bound type and an unbonded one
of its free type.  :math:`\Delta U` of a move is the topology term at the old
types plus the type term at the new topology, and its reverse goes the other
way round the same square of states, so the two agree to rounding of the
neighbour pair sum rather than bitwise.  On the test fixture the eqdump rows
agree with an independent potential energy to 1e-9, inside the tolerance
of ``dbcheck.py``.

*catalyst* and *coop* multiply the attempt scale, :math:`\nu F`, and leave
the target alone.  A move and its reverse have the same participants and so
the same set S, which gives the same F when the rules that can admit the
reverse carry the same keywords: the *on* and the *off* rule, the two *conv*
rules between two types, the *exch* rules of one bond type, and the *swap2*
rules of one bond type.  Setup refuses different keywords there, naming both
rules.  A move whose F is zero, by an inhibitor, has a reverse with F zero
too, and both leave the support before the numerical-domain check, so an
inhibitor cuts the reaction graph and never stops the run.

A pair energy that is not zero at its cutoff makes the run sample another
target: the dynamics samples the potential whose gradient is the force,
while the event rates book the energy the pair style returns, and inside the
cutoff the two differ by that value.
Setup warns once, one line per pair type with a nonzero energy at its
cutoff and at most ten, with the count of the rest on the last line.  It
checks the pairs whose 1-2 weight a move switches, when that weight is not
1, and with *newtype* every pair a retyped type takes part in.  Use
*pair_modify shift yes*.

*Reciprocity.*  Formation and dissociation share the gate shell; outside
it neither direction is possible and detailed balance is the trivial
:math:`0 = 0`.  A conversion has no geometric support and its inverse is
the required reverse rule.  An exchange is admitted when
:math:`r_{AB}, r_{AC} \le r_c`, which is the same condition read from the
product side; in this mode the released partner must also be an attacker
of the same rule (its type is *ktype*) and the created edge must join the
reactive pair, and a candidate that fails either is not enumerated, so no
one-way move exists.  A *keeper* does not break this: the atom that keeps
the bond is the same in both directions, so a rule that admits the forward
triple admits the reverse one.  A swap is admitted when all four distances lie
inside *rc*, again symmetric under reversal, and its products join the
reactive pair by construction.  Geometric supports decide which graphs are
reachable from which; they do not enter the target.  At fixed coordinates
the reaction graph may be disconnected, in which case the stationary
distribution is conditional on the component and no global mixing is
claimed.

The symmetry is exact on the ADMISSIBLE graphs.  In the on/off-only
domain a run started from a bond between a type pair the *on* rule cannot
form, or from a bead already above its *maxbond* cap, will see that bond
break and never re-form: dissociation matches on bond type alone.  Such a
graph carries zero target weight, so nothing is violated and the state is
transient, but it happens without a warning; the extended domain refuses
it instead.  The modelling consequence of the shared shell is real and
should be stated with any result: **a bond stretched beyond r2 cannot
break while it is stretched**.  It stays, and it can break when the pair
returns inside the shell.  Choose *r2* to cover the separations at which
dissociation must remain possible.

Each distinct transition is enumerated once and carries :math:`\nu` times
its own acceptance; no symmetry or multiplicity factor is added or
removed.  For four homogeneous sites with all pairs admitted, the four
families together act on the 25 coloured matchings of the sites, and the
generator the fix builds agrees row by row with an independent
enumeration.

.. _bk-calibration:

*Calibrating g_b.*  :math:`g_b` is **not** a standard-state binding free
energy.  Whatever the bond and pair potentials contribute is already in
:math:`\Phi`, so a measured constant maps to :math:`g_b` through the
configurational volume of the bound state in this model and a
standard-state conversion.  ``tools/dynbond/calibrate_gb.py`` makes that
conversion.  For one site pair, A of type *I* and B of type
*J*, dilute, with bound meaning a managed bond of type *b* in the graph,

.. math::

   K_c = \frac{[AB]}{[A][B]} = \frac{e^{-g_b/k_B T}\, v_b}{s}, \qquad
   g_b = \Delta G^\circ + k_B T \ln \frac{c^\circ v_b}{s}, \qquad
   \Delta G^\circ = -k_B T \ln K^\circ, \quad K^\circ = K_c\, c^\circ,

with :math:`s = 2` when *itype* equals *jtype* (identical sites, a pair
counted once) and 1 otherwise, :math:`c^\circ` the standard concentration,
and :math:`v_b` the configurational volume of the bound state,

.. math::

   v_b = e^{-(w_{12} - 1)\, d/k_B T} \int d^3 r\,
   \exp\!\left(-\frac{u_{\rm bond}(r) + w_{12}\, u_s(r)}{k_B T}\right),

where :math:`w_{12}` is the *special_bonds lj* 1-2 weight, :math:`d` the
pair energy at its cutoff, and :math:`u_s(r) = u_{\rm pair}(r) - d` inside
the cutoff and 0 outside.  With *pair_modify shift yes* :math:`d = 0`, and
that setting is recommended.  Otherwise the factor matters, because the
dynamics samples the potential whose gradient is the force, while the fix
books the energy the pair style's single() returns, and the two differ by
:math:`d` inside the cutoff.  For one LJ pair with a cutoff of 1.5 the
factor is 0.73, and the measured bound fraction was 0.210 against 0.211 with
it and 0.265 without.  The gate shell
does not enter :math:`v_b`.  It is the kinetic support, not the target.
For a harmonic bond :math:`K (r - r_0)^2` stiff against :math:`k_B T`,
:math:`v_b \approx 4 \pi r_0^2 \sqrt{\pi k_B T / K}`.

The relation assumes a dilute pair, whose unbound partner explores the whole
volume (one pair in a box of volume *V* is bound with odds
:math:`e^{-g_b/k_B T} v_b / V_u`, with :math:`V_u` the box less the pair's
excluded volume), and a site with one possible partner at a time.  It also
needs the dynamics to sample the target at fixed topology, which a finite
timestep does not quite do.  On an LJ pair with a harmonic bond of
stiffness 20 under Langevin dynamics, the bound fraction fell short of the
relation by 0.9 and 1.2 % at a timestep of 0.005 (two offsets, 50 seeds
each), and by 0.5 and 0.9 % at 0.0025.  The shortfall shrinks with the
timestep, and extrapolated linearly to zero it is :math:`-0.13 \pm 0.35`
and :math:`-0.47 \pm 0.45` %, so the relation holds within those errors.
It therefore holds up to a timestep bias of about 1 % at 0.005 on that
pair, which the tool does not correct.

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - units
     - length unit
     - :math:`c^\circ` at 1 M
   * - *real*
     - Angstrom
     - :math:`6.02214 \times 10^{-4}` per cubic Angstrom
   * - *metal*
     - Angstrom
     - :math:`6.02214 \times 10^{-4}` per cubic Angstrom
   * - *lj*
     - :math:`\sigma`
     - :math:`0.602214\, (\sigma / {\rm nm})^3` per :math:`\sigma^3`

The tool has two routes.  *volume* tabulates :math:`u_{\rm bond}` and
:math:`u_{\rm pair}` through LAMMPS itself, with :doc:`bond_write
<bond_write>` and :doc:`pair_write <pair_write>` run by the *lmp* binary on
the input's definitions up to its first *run*, so every bond and pair style
the mode admits works.  It prints :math:`v_b`, the step :math:`d` when there
is one, :math:`K_c` at the input's offset, and with ``--K0``, ``--dG0`` or
``--Kc`` the :math:`g_b` that gives that constant.  It applies when the
formation energy depends on the pair distance alone, and refuses, naming the
reason, a rule with declared angle, dihedral or improper terms, *newtype*,
*orient* or a per-site rule.  *shift* reweights a run of the model.
:math:`\Phi` is linear in :math:`g_b`, and :math:`N_b` is the only quantity
:math:`g_b` multiplies, so a run at :math:`g_0` gives every other offset,
:math:`P(N_b; g) \propto P(N_b; g_0)\, e^{-(g - g_0) N_b / k_B T}`, exact up
to sampling.  It reads the bonds of type *b*, the vector element
``f_ID[10+5Nrule+b]`` in this mode (*Nslot* equals *Nrule*, since the mode
refuses pathways), from the run's log or a *fix ave/time* file, and returns
the :math:`g_b` of a target mean bond count or bound fraction.  It says so
when the target lies outside the counts the run sampled.  It applies to
every model of the mode, and what it calibrates is that model's own
effective constant.

.. code-block:: bash

   python tools/dynbond/calibrate_gb.py volume in.pair --lmp lmp --K0 1000 --sigma-nm 0.5
   python tools/dynbond/calibrate_gb.py shift log.lammps --series nb.txt \
       --target-fraction 0.5 --nmax 1

*mode direct* has no offset.  For a reaction-limited pair, whose unbound
distribution stays at equilibrium because diffusion is fast against
:math:`k_{\rm on}`, with a constant :math:`k_{\rm on}` inside the shell
(the gate, or :math:`r < r_c`) and :math:`k_{\rm off}` at any separation,
:math:`K_c = (k_{\rm on}/k_{\rm off})\, v_{\rm shell} / s` with
:math:`v_{\rm shell}` the integral of :math:`e^{-u_s/k_B T}` over the shell,
which *volume* prints.  It is an approximation, stated as one, for
per-candidate rules.  A per-site rule weights a pair by its site's candidate
set, and a *catalyst* or *coop* modifier makes a rate depend on the
neighbourhood, so neither has this form.  *mode metropolis* mixes proposal
and acceptance and has no closed form worth stating.

The guarantee is about the reaction kernel at frozen coordinates.  If the
MD kernel preserves the same joint target at fixed topology, the
composition preserves it too, though the composition need not be
reversible.  Freezing the geometry is not itself a proof of anything, and
exact reaction sampling does not repair a biased integrator or a thermostat
whose temperature differs from the rate temperature.  Nothing here is a
statement about heat, chemical work or entropy production: the scalar
output accumulates :math:`\Delta U`, and the offsets never enter it.

*Energy and forces at an event.*  Every event changes the bond graph at
fixed positions and velocities.  The potential energy changes by
:math:`\Delta U`, which is recorded, not compensated, and the forces on
the participants change as well.  A zero :math:`\Delta U` does not imply a
zero force jump: two bond potentials can have equal values and unequal
slopes at one separation, and a swap redirects forces to different partners
even when the energies match.  The fix adds no smoothing, velocity rescaling
or transition path; a continuous potential-based description of exchange is
a different model.

*Temperature source.*  The rate law never uses the raw instantaneous
temperature of the few atoms involved.  A rate that depends nonlinearly on
*T* does not average to the rate at the average temperature, so a noisy
few-atom estimator shifts the mean rate; the size and the sign of that
shift depend on the rate law and on the distribution of the estimator, and
this fix makes no general claim about either.  *target* uses the given constant (the thermostat
setpoint) and *protocol* a prescribed function or table of the protocol
time; both are uniform, and the supplied rate sources above require one of
them.  *ema* maintains a per-atom exponential moving average of the
kinetic temperature with time constant *tau*, updated every window; the
rate of a candidate uses the mean of its participants' values.  The average
of an atom starts from the instantaneous global kinetic temperature.  *chunk*
computes per-chunk kinetic temperatures from the chunks defined by a
:doc:`compute chunk/atom <compute_chunk_atom>`.  Every atom that can react
must be in a chunk, and the run stops with an error otherwise.

.. _bk-output:

Restart, fix_modify, output, run start/stop, minimize info
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

A small identity record is written to :doc:`binary restart files
<restart>`: hashes of the kinetic DEFINITION (solver, mode, the rate
temperature and where it comes from, *Nevery*, and every rule's rate source
including expression text and table path) and of the table CONTENT actually
read.  A prescribed protocol's live sampling point is carried too, so a
continued run is told apart from a replayed one.  Restating the fix after
a :doc:`read_restart <read_restart>` is checked against both, and a mismatch
is an error rather than a silent continuation of a different process; the
two are reported separately, because an edited table file leaves the input
script unchanged.  Everything else the fix needs is restated in the input.

This applies to a purely Arrhenius fix as well: it too writes the record, so
a restart that restates it with a different *A*, *n*, *Ea* or *bell* is
an error.  The record is versioned.  Its
definition digest covers every field that decides
which events exist (each rule's kind, bond types including a conversion's
destination type, atom types including an *exch* rule's *keeper*, cutoffs
and shell, valence caps, selectors and rate source) and the per-type
offsets.  The record carries the reaction entropy accumulator and the undefined
count, so that both resume after a restart.  A *keeper* enters the digest
only when the keyword is given.  A
*newtype* map enters the digest the same way, only when a rule carries
one, and adding,
removing or changing a map is refused.  The order in which a rule writes
its *newtype* entries does not matter.  The atom types themselves are part
of the LAMMPS restart, so the types a run has changed survive it.  A rule's
*angle*, *dihedral* and *improper* declarations enter the digest only when
one of them names a type: *none* changes no event of a run that passes the
setup check, while adding,
removing or changing a type is refused.  The terms themselves are part of
the LAMMPS restart.  A rule's
*catalyst* and *coop* enter the digest only when the rule carries one, and
adding, removing
or changing one, a zero factor included, is refused.  The
*residence* keyword is not part of the digest, because the diagnostic
changes no event: a run written with *residence* *yes* continues with
*residence* *no*, or the reverse, and the continued events are the same.  A restart that restates any
of these differently is refused.  A restart file written by a build with a
different record
version is refused with a message naming both versions rather than
misread.  The bond types themselves are part of the LAMMPS restart, so a
converted or swapped topology survives a restart and atom migration
without any action by the fix.

The bond topology itself is part of the restart, and so is the accumulated
simulation time, so a prescribed protocol resumes where it stopped rather
than restarting at zero.  The event stream continues from the restart
timestep with the same rngseed keying.  The *ema* temperature accumulator is
re-initialized from the instantaneous global kinetic temperature.

This fix computes a global scalar: the cumulative potential energy change
caused by its events (the energy audit), in energy units.  It also
computes a global vector of length ``11 + Nslot + 4 Nrule + Nbt``, indexed
from one in the usual LAMMPS way, with *Nrule* the number of rule blocks and
*Nbt* the number of bond types.

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - element
     - meaning
   * - ``f_ID``
     - cumulative energy change of all accepted events (energy units)
   * - ``f_ID[1]``
     - cumulative *on* events
   * - ``f_ID[2]``
     - cumulative *off* events
   * - ``f_ID[3]``
     - cumulative *exch* events
   * - ``f_ID[4]``
     - rejected *metropolis* proposals, *swap2* included.
       Under *solver* *ssa* this stays
       zero: that solver samples accepted event rates and never draws a
       rejected proposal, so the number was never measured
   * - ``f_ID[5]``
     - total subwindows processed.  Under *ssa* it counts one reaction
       block per window
   * - ``f_ID[6]``
     - subwindows of the most recent window, same convention under *ssa*
   * - ``f_ID[6+q]``
     - cumulative accepted events of pathway slot *q*, in command order,
       with one slot for each rule that has no pathways and one for each
       named *path* (*conv* and *swap2* rules have a slot each)
   * - ``f_ID[7+Nslot]``
     - cumulative conversions (after the last slot)
   * - ``f_ID[8+Nslot]``
     - cumulative two-bond exchanges
   * - ``f_ID[9+Nslot]``
     - reaction entropy production accumulated over the events so far, in
       units of :math:`k_B` (see below)
   * - ``f_ID[10+Nslot]``
     - events whose reverse no rule declared, which contribute nothing to
       the element above
   * - ``f_ID[11+Nslot+4r]``
     - candidates of rule *r* at the start of the most recent window, with
       *r* counted from zero over the rule blocks in command order (see
       :ref:`the residence diagnostic <residence>` below)
   * - ``f_ID[12+Nslot+4r]``
     - geometric entries of rule *r* in the most recent window
   * - ``f_ID[13+Nslot+4r]``
     - geometric exits of rule *r* in the most recent window
   * - ``f_ID[14+Nslot+4r]``
     - the running mean residence *W* of a candidate of rule *r* in its
       reach, in time units, or -1 for a rule with no geometric condition
       and for every rule under *residence* *no*
   * - ``f_ID[10+Nslot+4Nrule+K]``
     - bonds of bond type *K* now, managed or not, summed over the ranks
       from the bond arrays when the element is read
   * - ``f_ID[11+Nslot+4Nrule+Nbt]``
     - neighbor builds the fix requested one step early since it was
       defined, so that every atom within the reach stayed present at a
       window start (see *Reach and communication cutoff*).
       It is not carried by a restart

The per-slot counts sum, per family, to ``f_ID[1]``, ``f_ID[2]``,
``f_ID[3]``, ``f_ID[7+Nslot]`` and ``f_ID[8+Nslot]``; a conversion or a
swap counts once, in its own family, never as on or off events.  The scalar
and the vector are "intensive".  The vector length is
``11 + Nslot + 4 Nrule + Nbt``: the residence elements come after
``f_ID[10+Nslot]``, the bond counts after those, and the
early neighbor builds last.  The residence elements are per rule, not per
pathway slot, because the named pathways of an *off* rule share their
parent's candidates.  With two rules and no pathways, rule 0 owns
``f_ID[13]`` to ``f_ID[16]`` and rule 1 owns ``f_ID[17]`` to ``f_ID[20]``, and
the bonds of type 1 are ``f_ID[21]``.

.. _residence:

Residence diagnostic
^^^^^^^^^^^^^^^^^^^^

The fix freezes the geometry for the length *D* of a window.  That is a
good approximation only if a candidate stays inside the reach of its rule
for many windows.  The fix measures this per rule at every window, unless
*residence* *no* is given, and it changes no event: the records of a run
are byte-identical with the diagnostic on and off.

**The list.**  Per rule, the candidates it could fire on at the
window-start geometry and topology, whatever their rate, each identified by
the tags that define it:

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - rule
     - the list
     - geometric condition (the reach)
   * - *on*
     - unbonded pairs of the rule's types whose first matching *on* row is
       this one, with both valence caps open
     - the separation inside the rule's *gate* shell or *rc*, and with
       *orient* each end inside its cone
   * - *exch*
     - (keeper, departing, attacker) triples with the bond live and the
       attacker free, after the *keeper* filter
     - keeper-departing and keeper-attacker both inside *rc*, and
       at least *rmin* where given
   * - *swap2*
     - the canonical quartet of one product matching, both bonds live
     - the two removed and the two created pairs inside *rc*, and in *gate*
       mode inside the shell and the cones of the *on* rules of the bond
       type
   * - *off*, *gate* and *equilibrium* modes
     - live bonds of the type whose first matching *off* row is this one
     - the separation inside the shell the rule inherits, and its cones
   * - *off* in the other modes, *conv*
     - live bonds of the type (for *off*, those whose first matching row
       is this one)
     - none

Bonded pairs are not in an *on* list, because long-lived bonds would
dominate the mean and hide a short free-pair residence.

**Entries and exits.**  A tuple that leaves the list is a *geometric exit*
when its geometric condition fails at the new window's positions, and a
topology exit otherwise: the pair bonded, a valence cap filled, the
attacker bonded elsewhere.  A tuple that joins the list is a *geometric
entry* when its condition did not hold at the previous window's positions,
and a topology entry otherwise, for example when a bond broke and its pair
became an *on* candidate.  Only geometric entries and exits are reported,
and only a geometric exit ends a residence.  A topology exit is censored,
so a fast reaction at frozen geometry does not read as a short residence.
The change of the list size from one window to the next is therefore the
geometric entries minus the geometric exits plus the topology entries
minus the topology exits.  The first window after the fix is defined, or
redefined after a :doc:`read_restart <read_restart>`, sets the baseline
and counts no entry or exit.  Entries and exits are seen at
window resolution only: a pair that enters and leaves between two windows
is invisible, and that is what the diagnostic is about.

**The mean residence.**

.. math::

   W = \frac{\sum_{\rm windows} N_{\rm now}\, D}{E + N_{\rm now}}

with *E* the geometric exits so far and :math:`N_{\rm now}` the size of the
list now.  Each window adds its list size times its own *D*, so a change
of the timestep between run commands keeps the exposure right, and the
ratio *D/W* uses the current *D*.  The exposure over the exits is the maximum-likelihood mean for a
constant rate of exits and Little's law in a steady state, and it needs no
age per tuple.  Counting the tuples still in the list as if they left now
keeps *W* below the exposure over the exits, by a factor that tends to one
as the exits come to outnumber the list.  *W* equals the elapsed time when
nothing moves and tends to the exposure over the exits in a long run.  *W* keeps its last
value while the list is empty and no exit has been seen.  For a rule with
no geometric condition the list size is reported, the entries and exits
are zero by definition, and *W* is -1.

**The convergence rule.**  The window must be small against the mean
residence: :math:`D/W \le 0.1`.  For a residence that is exponential with
mean *W*, the probability that a listed candidate leaves its reach within
one window is :math:`1 - e^{-D/W}`, 0.095 at the threshold.  So about one
reach episode in ten is shorter than the window that freezes it, and the
same share of the encounters that should be seen falls between two
windows.  A stricter threshold would be judged against a number that is
not known well enough: *W* carries a relative error of about
:math:`1/\sqrt{E}`, ten percent at the floor of 100 exits, and halving
*D/W* takes a window half as long, which doubles the enumeration cost.
Measured on a 1620-bead two-dimensional network with formation fast enough
that a pair in reach reacts within one residence about as often as not,
the bonded fraction moves by 0.12 % at *D/W* = 0.096, 2.2 standard errors,
and by 0.23 % at 0.18, 0.50 % at 0.35 and 1.47 % at 0.41.  The reference
is the same model at *Nevery* 2, a window five times shorter than the
first of these, and not *Nevery* 1.  At the cap of 0.1, with which these were measured,
at *Nevery* 2 the production solver's
subwindow is 0.01, as at *Nevery* 20 to 100, while at *Nevery* 1 it is
0.005, and *Nevery* 2 run with ``ratecap 0.05``, which halves its
subwindow, returns to the *Nevery* 1 value.  The step from *Nevery* 1 to 2
is therefore the subcycle truncation, not the frozen geometry.

A coarse window is understated.  *W* is seen at the window cadence, so a
coarse window misses the short episodes and joins an exit and a re-entry
between two windows into one long stay, and *W* grows with the window.
On that network the ratio read at *Nevery* 100 is 0.41 where *D* over the
residence seen at *Nevery* 1 is 0.99.  The window cadence can only lose
exits, never add them, while the exposure is unbiased, so in a steady
state the judged ratio of the warning (below) is a lower bound on *D* over
the true mean residence, at any value.  The reported *D/W* is not a bound:
its :math:`N_{\rm now}` term raises it early in a run.

**The warning.**  At the end of a run command the fix judges every rule
with a geometric condition that has at least 100 geometric exits and at
least as many exits as its list holds now.  It judges *D* over the
exposure per geometric exit, the sum of :math:`N_{\rm now} D` over the
exits alone, not *D/W*: *W* counts the tuples still listed as leaving now,
which lowers it while the list is large against the exits, early in a run,
and a warning given then would be a transient the run leaves behind.  The
judged ratio is the last column of the summary line.  When it exceeds 0.1
for any judged rule, the fix warns once, naming every rule over the
threshold with its ratio, and does not warn again for the life of the fix.
The same model therefore warns alike as one run command and as several
short ones.  A frozen system has no geometric exit and is never judged.
When it fires, lower *Nevery* until the judged ratio falls below 0.1, and
check that the observable you report does not move.

**The summary line.**  At the end of every run command that processed at
least one window, the fix writes one header line and one line per rule to
the screen and the log file:

.. code-block:: LAMMPS

   fix bond/kinetic dyn residence over 150 windows since the fix was defined, 50 in this run, D = 0.05: rule kind now new lost mean exits D D/W threshold judged
   bond/kinetic residence 0 on 154 13 6 0.533395 1740 0.05 0.0937392 0.1 0.0861173
   bond/kinetic residence 1 off 60 0 0 -1 0 0.05 none none none

*now*, *new* and *lost* are those of the last window, *mean* is *W*,
*exits* is *E*, and *judged* is *D* over the exposure per exit, the ratio
the warning uses.  The warning names it with the same word and value, for
example ``rule 0 (on) judged 0.170458, above 0.1``, so a script matches
*judged* in the warning and reads the last field of a ``bond/kinetic
residence`` line.  *mean* and *exits* cover every window since the fix was
defined, which is the first count of the header; the second is the share
of this run command.  Both read the same under ``run ... pre no``.  The
diagnostic does not change the *rxlog*.

**Lifetime, restart and ranks.**  The counts and the mean accumulate over
the life of the fix, across run commands, like the event counters, and
they are not written to the restart file.  The previous window's list survives
across run commands too,
so a loop of short runs counts the entries and exits at every boundary
between them.  It is set afresh only when the fix is defined, including
after a restart.  Atoms deleted, created or displaced by commands between
two runs therefore show as entries and exits at the next window, which
errs toward firing the warning.  A tuple
is counted once, by the owner of its smallest tag, as events are.  The
previous window's list travels with that atom when it migrates, so a
migration is neither an exit nor an entry, and the counts are identical on
any number of ranks for identical positions.  That needs the ghost cutoff
to cover the span of a tuple plus the neighbor skin, 2 *rc* plus the skin
for *exch* and *swap2*, which setup requires of every run on more than
one rank (see *Reach and communication cutoff*).
The lists use the separations the candidate enumeration computed.  The
entries and exits use the minimum image of the coordinate difference.

**Cost, and residence no.**  The diagnostic adds no enumeration.  The
*on*, *off* and *conv* lists are read off the candidate enumeration as it
runs, and the *exch* and *swap2* lists are copied from the solver's own
first build of the window.  What remains is work per tuple and per window,
so it is largest relative to the run at small *Nevery*.  Measured
on one core: 4 to 6 % of the run
time at *Nevery* 1 to 10 on a 1620-bead two-dimensional network with one
*on* and one *off* rule, about 1 % at *Nevery* 100 on the same network,
and 1 to 3 % on a 7200-bead three-dimensional exchange network at *Nevery*
20.  *residence* *no* removes that cost and
everything the diagnostic does: the four vector elements of every rule
then read 0, 0, 0 and -1, and no summary line is written.  What it gives
up is the warning, which is the one check the fix makes on whether *Nevery*
is short enough for the motion of the candidates.

.. _sigma:

Reaction entropy production
"""""""""""""""""""""""""""

The energy audit is a potential-energy change.  It is not heat and it is
not entropy.  For a Markov jump process the entropy given to the
environment by one jump :math:`x \to y` is

.. math::

   \sigma_{x \to y} \;=\; \log \frac{h(x \to y)}{h(y \to x)} ,

in units of :math:`k_B`, and that is what the fix reports: per event in the
*rxlog* column ``sigma_react``, and accumulated in ``f_ID[9+Nslot]``.  Both
event rates are read at the frozen coordinates of the window and at the
controls of that instant, so a prescribed temperature or pressure programme
enters through the rate laws exactly as it does everywhere else.

What the reverse move is depends on the family.  For *on* it is the *off*
rule of the bond just made, read at the coordination the two atoms have
after the formation and with the tension of the new bond, so that a Bell
factor is included; for *off* it is the *on* rule of the pair, enabled only
if the frozen separation lies in that rule's gate shell and the valence caps
admit it; for *conv* it is the reciprocal conversion; for *exch* it is the
departing atom attacking the new bond; for *swap2* it is the same rule read
on the product matching, which the forward event's own geometry enables.
Under *mode* *equilibrium* nothing has to be looked up at all: the
construction supplies both event rates, and the value is
:math:`-(\Phi_y - \Phi_x)/k_BT` exactly.

Both event rates are those of the graph transition, not of the rule or the
pathway that happened to draw the clock.  An *off* rule with named
pathways is one transition whose clock runs on the sum of its children, so
its forward event rate here is that sum, :math:`\sum_p k_p`, whichever *path*
fired, and the reverse of the matching *on* event reads the same sum; the
*rxlog* columns of the event still name the pathway and its own rate.  For
*exch* the forward event rate is the sum over every *exch* rule whose bond
type, attacker type, *keeper* and cutoff admit the triple, and the reverse
is the
same sum over the rules that admit the departing atom as the attacker of
the new bond, whether or not that is the rule that fired.  Each rule
counts only below its attacker cap: in the forward total when the attacker
carries fewer than its *maxbond* MC bonds before the event, in the reverse
when the departing atom carries fewer than MC after it.  Without
*maxbond* that is a free attacker and a departing atom left free.
The keeper is the same atom in both directions, so a rule whose *keeper*
excludes it contributes to neither: a chemistry written with a keeper
reports its reverse exactly where a rule declares one and undefined where
none does.
One *swap2* rule per bond type is allowed, so there is nothing else to
search there.  Every rate the lookup compares is formed in log space, as
the exact solver forms its event rates, so a declared reverse whose linear rate
would underflow or overflow a double still gives the finite log ratio it
has in exact arithmetic; undefined means that no rule declares the move,
that the geometry or the valence forbids it, or that the declared rate is
zero.

Under *mode* *gate* and *mode* *direct* the acceptance is one in both
directions, so :math:`\sigma` is the log ratio of the two rates.  Under
*mode* *metropolis* the acceptance contributes a further
:math:`-\Delta U / k_BT`.

A per-site *on* or *off* event has the exact value.  Its
forward event rate is the sum over its sites of :math:`k_s w F` at the start of
its subwindow, and the reverse is the event rate the reverse rule, per site or
not, gives the pair in the state of the subwindow start with this one event
applied.  Under *choose* *nearest* and *lowest* that weight is often 0, and the event
is then undefined.  A per-site *exch* or *swap2* event is undefined and
counted in ``f_ID[10+Nslot]``, and so is an exchange that a per-site *exch*
rule admits in either direction.  A per-candidate *exch* or *swap2* event
has the value given above.

When no rule declares the reverse move, or the geometry does not enable it,
the quantity does not exist.  That event is counted in ``f_ID[10+Nslot]``,
its *rxlog* column reads ``nan``, and it contributes nothing to the sum.  A
missing reverse rule is a statement about the model that was written, not
an infinite entropy production.

Three limits are worth stating plainly.

* **This is the reaction contribution only.**  The thermostat's
  contribution and the system term :math:`-\log p` are not in it, so the
  number is not the total entropy production of the coupled system and
  must not be reported as one.
* **It lives at frozen coordinates**, like every other event rate the fix
  forms, so it inherits the approximation of the reaction window.
* **Under the exact solver it is computed only in** *mode* *equilibrium*,
  where the construction supplies the reverse event rate.  Under the other
  modes the exact solver leaves every event undefined; the subcycled
  solver, which is where a driven protocol runs, has the general lookup.

The sum runs over the event stream, which is independent of the number of
MPI ranks, so its value is too.  The order of the additions is not: each
rank sums the events it owns and the partial sums are combined, so the
total agrees across decompositions to rounding rather than bitwise.  The
per-event column is independent of that and agrees exactly for pair events.
For an *exch* event it agrees to rounding: its value can differ in the last
digits between decompositions, about :math:`10^{-15}` on a small box.  So can
the *dU* column of the *elog* for a *swap2* event whose
atoms straddle a rank boundary: on 2 and 4 ranks, 202 such lines differed
from one rank by at most :math:`6.2\times 10^{-15}`.  The events themselves
are the same.  Both the
accumulator and the undefined count are carried through a restart in the
fix's restart record, as global totals that the reading run places on rank
0, so a continued run resumes them; the energy audit and the event
counters are not carried and start at zero when the fix is redefined, so a
per-event ratio read from the vector of a continued run mixes a resumed
sum with fresh counts.

The *rxlog* file, if requested, opens with one ``M`` line naming the solver,
the mode, the rate-temperature source, *Nevery*, the timestep and the unit
style, followed by ``accept bond`` and ``mtemp ID`` when they are set, and one ``S`` line per prescribed control and per (rule, pathway)
naming its rate source: for a table, the axis, the file and its content
hash; for an expression, the text.  Each ``S`` line also states whether the
number is a ``proposal-rate`` or a ``final-hazard``, which is the whole
distinction *direct* mode makes.  Under *mode* *equilibrium* a rule's ``S``
line names the source ``equilibrium`` and records :math:`\nu`, :math:`g_0`,
:math:`k_B T`, the unit style and the construction, so that a reader can
reconstruct both accepted event rates from the metadata and the :math:`\Delta
U` of each event; :math:`\nu` is the attempt scale, not an event rate.  A
per-state export of every enumerated event with its accepted event rate is
available through *eqdump* for the offline diagnostic
``tools/dynbond/dbcheck.py``; the file (format version 2) keys states by typed edges
(``a-b:type``) and records every family with the canonical ids above, in
every mode, serial only.  The ``H`` lines of a block are
sorted by kind (on, off, exch, conv, swap2), then by the four ids and the
two bond types, so that their order does not depend on the order in
which the fix enumerated them.  The *elog* has six columns; a ``conv``
line appends the bond types before and after ``dU``, a ``swap2`` line
appends the fourth id and, on a rule of two bond types, the type ``id1``-``id3``
took, and a line of a rule with *catalyst* or *coop* ends
with F, the multiplier its event rate carried.  One ``W`` line per window then records the
frozen *T* and *p* and the START time of the interval that window stands
for, for every window including the ones in which nothing happened.  Both
declaration lines are written at the first window, so the *Nevery* and
timestep they report are the ones the run used.

Beyond those, the file carries per-event lines (rule and pathway
identity, participants, dU, rate temperature, signed tension, the input
event rate in log form and the accepted event rate in both forms,
the fourth participant and the bond types before and after the
event; the channel column reads ``conv`` or ``swap2`` for those
families, and the ids are canonical: ``on``/``off``/``conv`` with
id1 < id2, ``exch`` with id1 the keeper, id2 the departing and id3 the
attacking atom, ``swap2`` removing id1-id2 and id3-id4 and creating id1-id3
and id2-id4) and one summary line per pathway per window (accepted events in that window, eligible
candidate time, the exposure of the accepted event rate, and that of the input
event rate, the
last switching to a labelled log-space value if the linear one overflows).
Windows with no event and the interval after the last event of a window are
included, so a rate estimated from these exposures is not biased.  Under
*ssa* the exposures are exact integrals over piecewise-constant reaction
states and are labelled ``exact-accepted``; under *subcycle* they are a
subwindow quadrature of the proposal rates and are labelled
``approx-proposal``.  The time column is an offset inside the reaction
block, not a coordinate-resolved MD reaction time: every event of a window
is applied to the configuration at that timestep.  The file is opened for
writing when the fix is defined, so a restart that redefines the fix starts
a new file rather than appending; cumulative counters restart with it.

For a rule with *catalyst* or *coop* the input event rate of an
event line is log(k F), the event rate of that candidate at that instant, and
the line ends with F, so the typed rate is exp(log_input_hazard) / F.  The
summary exposures of that rule include F as well, so the realized rate per
candidate and the mean accepted event rate read from them compare as for any
other rule.  The rule's ``S`` lines name the modifiers after the source.

No parameter of this fix can be used with the *start/stop* keywords of the
:doc:`run <run>` command.  This fix is not invoked during :doc:`energy
minimization <minimize>`.

Restrictions
""""""""""""

This fix is part of the DYNBOND package.  It is only enabled if LAMMPS was
built with that package.  See the :doc:`Build package <Build_package>` page
for more info.

Requires a :doc:`molecular atom style <atom_style>` with bonds, an atom
map, a :doc:`pair style <pair_style>` supporting single() calls, a
:doc:`bond style <bond_style>`.  Any 1-3 and 1-4
:doc:`special_bonds <special_bonds>` weights are accepted.  Pairs with an
exactly zero weight are deleted from neighbor lists,
so the fix adds them from a walk of the bond graph, on owned and ghost
rows alike.  The bonded potential of a managed bond
type must keep the two atoms within the communication cutoff: a bond style
that exerts no restoring force (e.g. *zero*) lets gate-mode pairs drift
apart while switching is forbidden outside the shell, which fails in
parallel with a missing-bond-atoms error.  The same requirement applies
to 1-3 partners created through a multivalent hub (e.g. the two P ends
of a P--C--P triple with a divalent linker C): two soft bonds of maximum
thermal extension :math:`b_{\rm max}` place the 1-3 pair up to
:math:`2b_{\rm max}` apart, and the communication cutoff must cover that
distance or the run stops with a needs-ghost-atoms error.  No setup check can
see this, because :math:`b_{\rm max}` is a property of the run: measure it
over a run of production length with the two lines below, read
``f_h[4]``, the longest bond sampled, at the end, and set ``comm_modify
cutoff`` to at least twice that, with a margin.

.. code-block:: LAMMPS

   compute  bl all bond/local dist
   fix      h all ave/histo 1 1 1 0.0 3.0 150 c_bl mode vector ave running

For the same reason a managed
bond stretched beyond the neighbor-list range (pairwise cutoff plus skin)
becomes invisible to its *off* channel, silently suppressing dissociation:
under strong mechanical loading, choose a pairwise cutoff that covers the
largest bond extension at which rupture must remain possible.  Single bonds only: the fix never changes
charges and makes no template chemistry (see :doc:`fix bond/react
<fix_bond_react>`).  Angle, dihedral and improper terms follow the
declarations of :ref:`Angle, dihedral and improper terms <bk-terms>`.  A
model that defines an angle, dihedral or improper style is refused, in
every mode and under both solvers, when an *on*, *off*, *exch* or *swap2*
rule does not declare the kind, with a message naming the keyword.  A
declared type is refused with *special_bonds* *angle* *yes* or *dihedral* *yes*,
since the fix rebuilds the 1-3 and 1-4 lists from the bonds alone as
:doc:`fix bond/create <fix_bond_create>` does (and so are 1-3 or 1-4
weights other than 1 with those settings), and with styles
whose single term cannot be evaluated or is not symmetric under reversal:
accelerator suffixes, *hybrid* for dihedrals and impropers (an
*angle_style hybrid* is accepted when every sub-style
would be), the *class2* styles, the *charmm* and *charmmfsw*
dihedrals (they book their 1-4 pairs into the pair energy) and the *ring*
improper.  An atom whose reserve of angles, dihedrals, impropers or
special neighbors is full stops the run with a message naming the
*extra/.../per/atom* keyword of :doc:`read_data <read_data>` or
:doc:`create_box <create_box>`.  The communication cutoff must reach two
bonds beyond every atom of an event, about *rc* plus twice the longest
bond, or the event stops the run with a message.  Making or breaking a
bond re-weights the 1-3 and 1-4 pairs around it.  The
event energy books, for every pair whose special class changes, the
pair energy at its new weights minus that at its old weights at the frozen
geometry, the class being the graph distance up to 3, as LAMMPS builds its
special lists.  It is computed
from the graph within two bonds of the event, the reach the term code
needs.  Each energy is evaluated apart, because the *coul/long* and
*coul/dsf* styles are not proportional to their weights.  A pair that
LAMMPS leaves out of its lists counts zero: one excluded by
:doc:`neigh_modify exclude <neigh_modify>`, and one of a class whose
weights are both zero when LAMMPS drops such pairs (it keeps them with
*kspace* and with some pair styles; the fix reads LAMMPS's own choice).
The graph walk that finds candidates at a zero weight skips excluded
pairs too.  With 1-3 or 1-4 weights other than 1, *neigh_modify include*
is refused, and so are *special_bonds* *angle yes* and *dihedral yes*:
the fix reads the special class of a pair from the bonds alone, as it
rebuilds the special lists.  r-RESPA is not
supported.  An *on* shell must not exceed the pairwise cutoff of the types
involved.  With a bond style that has a maximum length, keep every *rc* or
shell that can make a bond (*on*, *exch*, *swap2*) below the length at
which the style starts to warn.  :doc:`bond_style fene <bond_fene>` caps
its logarithm and prints "FENE bond too long" once :math:`1 - (r/R_0)^2 <
0.1`, that is :math:`r > \sqrt{0.9}\,R_0 \approx 0.95\,R_0`, so keep
*rc* below about :math:`0.94\,R_0`.  The fix evaluates the energy of a
candidate's product bonds through the style, so a longer candidate prints
the warning, with a capped energy that makes a *metropolis* acceptance
negligible but alarms a user, and under *mode* *direct* such a bond would
be made at that length.  New bonds require reserved topology
space (*extra/bond/per/atom* and *extra/special/per/atom* in
:doc:`read_data <read_data>` or :doc:`create_box <create_box>`).

*Reach and communication cutoff.*  At every window start the fix must
hold every atom within the reach of an owned atom: the outer edge of
each *on* shell and each *exch* and *swap2* *rc*, and in parallel
2 *rc* for *exch* and *swap2*, because the fourth atom of a swap, or the
departing partner of an exchange, can be that far from the atom whose
owner must see the whole event.  The ghost atoms are those within the
communication cutoff of a subdomain at the last neighbor build, and the
atoms have moved since, so setup requires a communication cutoff of at
least the reach plus the neighbor skin and otherwise stops with a message
that names the value to give :doc:`comm_modify <comm_modify>` *cutoff*.
At each window the fix measures how far every atom has moved since the
last build and how far an owned atom lies outside its subdomain of then.
If the reach plus the two, plus the motion of the box, passes the cutoff,
then on an orthogonal box with brick communication the fix tests every
periodic image of every owned atom against the ghost region of every rank
at the last build, and stops the run only if an image that lay outside it
lies within the reach of that rank's atoms now.  On a triclinic box, under
tiled communication and with the requested list (below) the bound alone
stops the run.  Under :doc:`neigh_modify <neigh_modify>` *check yes* a
stop is made rare by a look-ahead: in the step before each window the fix
predicts the positions at the window from the velocities and the last
forces, with a margin for the change of the forces, and where the window
would fail it requests the neighbor build in that step, one step early.
The margin is a heuristic that bounds nothing about the coming forces (a
thermostat's random force or rescaling, a stiff collision), and the window
check backs it, so a run where it falls short stops rather than losing a
candidate.  On orthogonal boxes the exact test makes early builds very
rare (none in 50 000 steps of a gas at the margin); with the bound alone,
on a triclinic box, they were about 5 % of the builds of the same gas, and
no run stopped under *check yes*.  Such a build
moves no atom, but if it wraps an atom across the periodic box or bins it
anew, the arithmetic of the MD after it differs in its last digits from a
run without it.  The number of these builds is the last element of the
vector and is printed at the end of a run.  Under *check no*, or *every*
N without a check, the build schedule is the user's, and the window check
stops a run whose atoms moved too far.

With *exch* or *swap2* the fix bins the atoms of its group itself at each
window and visits every pair inside the reach.  With
:doc:`neigh_modify <neigh_modify>` *exclude* or *include*, which remove
pairs the binning would not, the fix requests a neighbor list with ghost rows
instead, at the
reach.

No decomposition is refused for holding several ghost images of an atom.
The fix reads every pair
distance around an atom the rank owns, or around the ghost image nearest
its subdomain.  Where a rank holds several images (the largest subdomain plus
twice the ghost cutoff beyond the box in a split
periodic dimension), 360 frozen runs of an 8 x 8 x 8 lattice
on 2, 3 and 4 ranks along x, a 2 x 2 grid and uneven splits gave the
one-rank events with every dU equal to 1e-12, and the same lattice in a
triclinic box and in motion agreed with one rank too.

*newtype* has restrictions of its own.  In *mode* *equilibrium* the
types must be a function of the bond graph (see that mode).
With per-type masses a map between two
types of different mass is refused, at setup where the rule fixes the old
type and at the event for the *exch* roles *departing* and, without
*keeper*, *keeper*, because it would change the kinetic energy and the
momentum.  Per-atom masses (*rmass*) are not affected.  *mode* *metropolis*
with *newtype* is refused outside the energy domain stated above, and in
every other mode the type change is then left out of the audit with a
warning.  A Bell factor with *newtype* is accepted when the *on* rules make
more than one bond type: a type change can
move a pair to an *on* rule of another bond type inside the window, and the
Bell factor then reads the frozen tension of the bond type the pair carries
at that moment, in the subcycle bound, which covers every bond type the pair
can reach, as in both solvers.  In parallel the rank that counts an event needs the whole pair
neighborhood of every bead it retypes, and the run stops with an error
naming the *comm_modify* *cutoff* it needs if that is not on the rank.  A
retyped bead must not lie within the largest pair cutoff of its own
periodic image, so that the pair energy of its type change is a sum over
distinct pairs: the run stops with an error otherwise, which a box at
least twice the largest pair cutoff in every periodic direction avoids.  A
group defined by type is not updated when a type changes, as with every
other command that changes types: membership is decided when the group is
defined.  The value WHO of a *newtype* on an *on* rule, or on a *swap2*
rule that names *itype*/*jtype*, must be one of those types.  A map to the
same type, a repeated WHO, an atom type out of range and an atom type
given as WHO on *exch* are errors.

*solver* *ssa* is advertised only on a narrow domain and refuses anything
outside it at setup, leaving the default solver usable.  *mode* *direct*
carries the same energy restrictions under both solvers, so that treating a
supplied number as the final event rate extends no force-field claim.  They
require all of:

* *temp* *target* or *temp* *protocol*, a uniform rate temperature.  The
  supplied *barrier*, *rate* and *lograte* sources require one of these too,
  under either solver: *ema* and *chunk* are per-atom and are available with
  the Arrhenius fields.
* An energy exhausted by the pair, bond, angle, dihedral and improper
  terms, so a long-range style is rejected because its contribution to dU
  cannot be seen.  Angle, dihedral and improper styles are accepted
  on the conditions of :ref:`Angle, dihedral and improper terms <bk-terms>`.
* Any 1-3 and 1-4 :doc:`special_bonds <special_bonds>`
  *lj* and *coul* weights: the event
  energy books the re-weighting of the 1-3 and 1-4 pairs (see
  Restrictions).
* A pair style from the supported set: *zero*, *lj/cut*, *lj/expand*,
  *soft*, *morse*, *table*, *harmonic/cut*, *yukawa*, *lj96/cut*,
  *lj/gromacs* and *nm/cut*, with the usual accelerator suffixes.  A
  many-body style is refused, and so is *hybrid*, whose sub-styles cannot be
  inspected from inside the fix; use *solver* *subcycle* for those.  Note
  that a ``single()`` method is not by itself evidence of a pairwise
  additive energy: :doc:`pair_style eam <pair_eam>` provides one that reads
  cached whole-system embedding information.

*mode* *equilibrium* is narrower still; its domain is listed under
Description and every requirement is checked at setup with a specific
error rather than silently ignored: *solver* *ssa*; *temp* *target*; one
*on* rule and one *off* rule on the formation type with a *gate* shell; at
most two managed bond types with an offset each; *conv* rules in
reciprocal pairs; *exch* attackers and *swap2* pairs within the one
reactive atom-type pair; *maxbond 1 1* and an admissible initial graph in
the extended domain, or caps equal to the *exch* rules' *maxbond* with
*exch* rules alone on one managed bond type; no rate keyword, *bell*, *pathways*, *coord*, *state*
or *statevar*; the same energy domain as *solver* *ssa*.

*conv* and *swap2* rules are supported in *mode* *direct*, *mode*
*metropolis* and *mode* *equilibrium*, and *swap2*
also in *mode* *gate*, under both solvers in *direct*,
*metropolis* and *gate* mode; they
take no
*bell*, *coord*, *state* or *pathways*; two *conv* rules for the same
(source, destination) pair, or two *swap2* rules for one bond type, are
refused rather than summed; a *conv* rule cannot be combined with a *bell*
factor anywhere in the fix, because the frozen bond tension a Bell factor
uses refers to one bond type.

*eqdump* writes one block per ssa enumeration and is refused on more than
one rank, because the per-state blocks of one file would interleave.

The default solver carries none of these restrictions.  It works in linear
rates, though, so it refuses a rate whose linear form is not finite even
where the mathematics is fine: ``A 1`` with ``Ea 800`` and a Bell factor
contributing ``+800`` is the ordinary rate ``exp(-800 + 800) = 1``, but
evaluated as ``exp(-800) * exp(800)`` it is ``0 * inf``.  Rescale *A* and
*Ea*, or use *solver* *ssa*, which forms the same event rate in log space.

*rc* is refused in *off* and *conv* blocks, which have no cutoff of
their own; take an off rule's distance condition from *gate* mode instead.

Two consequences of the rules are worth stating because they
surprise people.  In *gate* mode an *off* row inherits the shell of the *on*
row for its bond type, so a bond made by an exchange with a partner outside
that shell cannot break *while it remains outside the shell*; with frozen
geometry that is permanent, while in a moving system the pair may drift back
in and break then.  Use *metropolis* mode if breaking should not be gated on
separation at all.  And an *exch* row without *keeper* does not say which
endpoint keeps the bond, so :math:`A\!-\!B + C` may also give
:math:`B\!-\!C` when *C* lies inside *rc* of *B*.  That is the right
reading for a symmetric exchange and the wrong one for a chemistry whose
two bonded ends differ, where it makes bonds the chemistry forbids; name
the end that keeps the bond with *keeper*.

There is one spelling.  *swap2* names the pair its created edges must join
with *itype*/*jtype*, and the same could be written on an *exch* row, since
its created edge is (*keeper*, *ktype*).  It is not accepted there: *ktype*
already fixes one end of that edge, so the second type would be redundant,
and a chemistry states which end keeps the bond rather than which pair the
product is.  *keeper* says the first directly.

Related commands
""""""""""""""""

:doc:`fix bond/create <fix_bond_create>`,
:doc:`fix bond/break <fix_bond_break>`,
:doc:`fix bond/swap <fix_bond_swap>`,
:doc:`fix bond/react <fix_bond_react>`,
:doc:`fix property/atom <fix_property_atom>`

Default
"""""""

mode = gate, solver = subcycle, press = 0.0, ratecap = 0.02,
maxevents = 10000000, residence = yes, n = 0, bell = 0, maxbond = 0 0 (unlimited) on on
and 1 (a free attacker) on exch,
coord = ``* *``, state = ``* *``, exch keeper = either end of the bond,
newtype = no atom type changes, swap2 itype/jtype = any (the reactive
pair in *mode* *equilibrium*), elog, rxlog and eqdump off, g0/gb/nu none.  Every rule's rate
source defaults to the Arrhenius fields, which then require *A* and *Ea*.
*rngseed* and *temp* have no defaults and must be given.  The full table
is under `Defaults in one place`_.
