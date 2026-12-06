#!/usr/bin/env python3
"""Generate DD (double-double) polynomial coefficients for multifloats.

Single source of truth for the polynomial and conversion constants
used by the C++ kernels: the generated header is included only by
src/multifloats_math.cc (and so by the src/float64x2/*.inc and
src/complex64x2/*.inc kernels it pulls in), not by the public header.
The Fortran module does not use any generated constants (its DD_* named
constants are defined directly via the DD_CONST macro in
fsrc/multifloats.fypp).

Writes:
    src/dd_constants.hh — C++ inline constexpr arrays

Usage:
    python3 codegen/gen_constants.py          # regenerate the header
    python3 codegen/gen_constants.py --check  # verify without writing;
                                              # exits 1 if the committed
                                              # header is out of date

Requirements: mpmath (pip install mpmath)
"""

import io
import os
import re
import sys
from mpmath import mp, mpf, log, log10, factorial, pi
from mpmath import bernoulli, sqrt, gamma as mpgamma, findroot, digamma

mp.dps = 60  # 60 decimal digits — well above DD's ~32

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.dirname(SCRIPT_DIR)
CPP_OUT = os.path.join(PROJECT_DIR, "src", "dd_constants.hh")


# =============================================================================
# Utility
# =============================================================================

def to_dd(value):
    """Split an mpf value into (hi, lo) double-double pair."""
    hi = float(value)
    lo = float(value - mpf(hi))
    return hi, lo


def to_td(value):
    """Split an mpf value into (hi, mid, lo) triple-double triple (~159 bits)."""
    hi = float(value)
    mid = float(value - mpf(hi))
    lo = float(value - mpf(hi) - mpf(mid))
    return hi, mid, lo


def _double_bits(x):
    import struct
    return struct.unpack('<q', struct.pack('<d', float(x)))[0]


def _bits_double(bits):
    import struct
    return struct.unpack('<d', struct.pack('<q', bits & ((1 << 64) - 1)))[0]


def verify_dd(value, hi, lo):
    """Verify |value - (hi+lo)| / |value| < tol. Returns relative error."""
    dd = mpf(hi) + mpf(lo)
    if value == 0:
        return abs(float(dd))
    return float(abs((dd - value) / value))


def verify_td(value, hi, mid, lo):
    """Verify |value - (hi+mid+lo)| / |value|. Returns relative error."""
    td = mpf(hi) + mpf(mid) + mpf(lo)
    if value == 0:
        return abs(float(td))
    return float(abs((td - value) / value))


# =============================================================================
# Constant definitions
# =============================================================================

def gen_exp2_coefs(n=14):
    """c[k] = (ln2)^k / k!"""
    ln2 = log(mpf(2))
    return [ln2**k / factorial(k) for k in range(n)]


def gen_log2_coefs(n):
    """c[k] = 2/((2k+1)*ln2)"""
    ln2 = log(mpf(2))
    return [mpf(2) / ((2*k + 1) * ln2) for k in range(n)]


def gen_log2_table(n=32):
    """log2 lookup: centers[i] = 1 + (2i+1)/64, values[i] = log2(centers[i])."""
    centers = [1.0 + (2*i + 1) / 64.0 for i in range(n)]
    values = [log(mpf(c)) / log(mpf(2)) for c in centers]
    return centers, values


def gen_log2_values_extra(n=32):
    """Third-limb residual for log2 centers: log2(c) - (hi + lo), as doubles.

    Used by pow_full to carry log2(m) as a triple-double so that y*log2(m)
    retains accuracy proportional to |y|*ulp_dd instead of
    |y|*|log2(x)|*ulp_dd. log2_full / log2_kernel ignore this array.
    """
    centers = [1.0 + (2*i + 1) / 64.0 for i in range(n)]
    extras = []
    for c in centers:
        v = log(mpf(c)) / log(mpf(2))
        hi, lo = to_dd(v)
        extras.append(float(v - mpf(hi) - mpf(lo)))
    return extras


def gen_exp2_table(n_half=128):
    """T[k] = 2^((k - n_half) / (2*n_half)) for k = 0..2*n_half, as DD values.

    Combined with a small-r Taylor on the residue |r| <= 1/(4*n_half), this
    replaces the divide-by-8 + cube-three-times exp2 reconstruction. n_half=128
    gives 257 entries spanning 2^-1/2 .. 2^+1/2 at 1/256-unit spacing.
    """
    return [mpf(2) ** (mpf(k - n_half) / (2 * n_half))
            for k in range(2 * n_half + 1)]


def gen_sin_taylor(n=13):
    """sin(x)/x Taylor: c[k] = (-1)^k / (2k+1)!"""
    return [(-1)**k / factorial(2*k + 1) for k in range(n)]


def gen_cos_taylor(n=13):
    """cos(x) Taylor: c[k] = (-1)^k / (2k)!"""
    return [(-1)**k / factorial(2*k) for k in range(n)]


def gen_sinh_taylor(n=9):
    """sinh(x)/x Taylor: c[k] = 1 / (2k+1)!"""
    return [mpf(1) / factorial(2*k + 1) for k in range(n)]


def gen_asinh_taylor(n=15):
    """c[k] = (-1)^k (2k)! / (4^k (k!)^2 (2k+1))"""
    return [(-1)**k * factorial(2*k) / (4**k * factorial(k)**2 * (2*k + 1))
            for k in range(n)]


def gen_atanh_taylor(n=15):
    """c[k] = 1/(2k+1)"""
    return [mpf(1) / (2*k + 1) for k in range(n)]


def gen_expm1_taylor(n=25):
    """expm1(x)/x Taylor: c[k] = 1/(k+1)!

    expm1(x) = x * (1 + x/2! + x²/3! + ... + x^(n-1)/n!). For |x| < 0.5 with
    n=25, the truncation x^n/(n+1)! ≈ 0.5^25/26! ≈ 6e-35 sits well under
    DD precision (2^-106 ≈ 1.2e-32).
    """
    return [mpf(1) / factorial(k + 1) for k in range(n)]


def gen_log1p_taylor(n=18):
    """log1p narrow-path: log1p(y) = t * Σ c[k] · t^(2k),  t = y/(2+y).

    Starts from log1p(y) = 2·atanh(y/(2+y)); baking the leading 2 into the
    coefficients lets Horner return the full value in one t-multiply. For
    |y| < 0.25 (|t| < 0.112), n=18 drives the tail below DD precision.

    c[k] = 2/(2k+1)
    """
    return [mpf(2) / (2*k + 1) for k in range(n)]


def gen_stirling_coefs(n=13):
    """c[k] = B_{2k} / (2k*(2k-1)), k=1..n"""
    return [bernoulli(2*k) / (2*k * (2*k - 1)) for k in range(1, n + 1)]


def extract_float128_arrays(path):
    """Extract __float128 constant arrays from a libquadmath .c file.

    Returns dict mapping array name to list of mpf values.
    """
    with open(path, 'r') as f:
        content = f.read()
    pattern = re.compile(
        r'static const __float128\s+(\w+)\[[^\]]*\]\s*=\s*\{([^\}]+)\};',
        re.MULTILINE)
    result = {}
    for m in pattern.finditer(content):
        name = m.group(1)
        vals_str = m.group(2)
        vals = []
        for v in vals_str.split(','):
            v = re.sub(r'/\*.*?\*/', '', v, flags=re.DOTALL)
            v = v.strip().replace('Q', '').replace('L', '')
            if v:
                vals.append(mpf(v))
        result[name] = vals
    return result


# =============================================================================
# Collect all constants
# =============================================================================

def collect_all():
    """Return ordered list of constant groups. Each is a dict with:
       kind: 'scalar' | 'scalar_td' | 'array' | 'array_td' | 'dp_array'
             | 'cw4' | 'exp2_clamp' | 'exp_clamp' | 'section'
       name, comment, and value data.
    """
    groups = []

    def scalar(name, value, comment):
        hi, lo = to_dd(value)
        groups.append(dict(kind='scalar', name=name, hi=hi, lo=lo,
                           exact=value, comment=comment))

    def scalar_td(name, value, comment):
        """Triple-double scalar — emits _hi, _lo, and _lo2 limbs."""
        hi, mid, lo = to_td(value)
        groups.append(dict(kind='scalar_td', name=name, hi=hi, mid=mid, lo=lo,
                           exact=value, comment=comment))

    def array(name, values, comment):
        pairs = [to_dd(v) for v in values]
        groups.append(dict(kind='array', name=name,
                           hi=[p[0] for p in pairs],
                           lo=[p[1] for p in pairs],
                           exact=values, comment=comment))

    def array_td(name, values, comment):
        """Triple-double array — emits _hi[], _lo[], and _lo2[] limbs."""
        triples = [to_td(v) for v in values]
        groups.append(dict(kind='array_td', name=name,
                           hi=[t[0] for t in triples],
                           mid=[t[1] for t in triples],
                           lo=[t[2] for t in triples],
                           exact=values, comment=comment))

    def dp_array(name, values, comment):
        """Single-precision (dp only) array — no lo part."""
        groups.append(dict(kind='dp_array', name=name,
                           values=values, comment=comment))

    def section(name, source, notes=''):
        """Separator + provenance block emitted inline + collected for the TOC.

        `source`  — canonical citation (e.g. 'libquadmath erfq.c', 'mpmath Taylor').
        `notes`   — one-line fit interval / scheme note shown in the TOC.
        """
        groups.append(dict(kind='section', name=name,
                           source=source, notes=notes))

    # --- Conversion constants ---
    section('CONVERSION',
            'mpmath (60 dp precision)',
            'log2(e), ln(2), pi, 1/pi, pi/2 Cody-Waite 3-part, ...')
    scalar_td('log2_e',    1 / log(mpf(2)),        'log2(e)')
    scalar('ln_2',         log(mpf(2)),            'ln(2)')
    scalar('log10_2',      log10(mpf(2)),          'log10(2)')
    scalar_td('log2_10',   log(mpf(10)) / log(mpf(2)), 'log2(10) = 1/log10(2) — for exp10')
    scalar('ln_10',        log(mpf(10)),           'ln(10) — for exp10')
    scalar('inv_ln10',     mpf(1) / log(mpf(10)),  '1/ln(10) = log10(e) — for log10p1')
    scalar('inv_pi',       1 / pi,                 '1/pi')
    scalar_td('pi_dd',     pi,                     'pi')
    scalar('half_log_2pi', log(2 * pi) / 2,        '(1/2)*log(2*pi)')
    scalar('log_pi',       log(pi),                'log(pi)')

    # pi/2 Cody-Waite 4-part. cw1..cw3 carry ~161 bits (unchanged from
    # before); cw4 pushes the residual to ~214 bits for TD sincos kernels.
    p = pi / 2
    cw1 = float(p)
    cw2 = float(p - mpf(cw1))
    cw3 = float(p - mpf(cw1) - mpf(cw2))
    cw4 = float(p - mpf(cw1) - mpf(cw2) - mpf(cw3))
    groups.append(dict(kind='cw4', name='pi_half_cw',
                       v1=cw1, v2=cw2, v3=cw3, v4=cw4,
                       comment='pi/2 Cody-Waite 4-part (~214 bits; cw4 is TD-precision tail)'))

    section('ERF_RATIONAL',
            'libquadmath erfq.c (GCC, LGPL)',
            'erf(x) near 0 and near 1 via two distinct rational fits')
    # erf efx
    scalar('erf_efx', 2 / sqrt(pi) - 1, '2/sqrt(pi) - 1')
    # erf(1) — this is intentionally just a hi part (rounded to exact dp)
    groups.append(dict(kind='scalar', name='erf_const',
                       hi=0.845062911510467529296875, lo=0.0,
                       exact=mpf('0.845062911510467529296875'),
                       comment='erf(1) rounded to exact dp'))

    # --- erf/erfc rational approximation (from libquadmath erfq.c) ---
    # erf(x) = x + x*P(x^2)/Q(x^2), |x| < 7/8
    array('erf_TN1', [mpf(s) for s in [
        '-3.858252324254637124543172907442106422373E10',
        ' 9.580319248590464682316366876952214879858E10',
        ' 1.302170519734879977595901236693040544854E10',
        ' 2.922956950426397417800321486727032845006E9',
        ' 1.764317520783319397868923218385468729799E8',
        ' 1.573436014601118630105796794840834145120E7',
        ' 4.028077380105721388745632295157816229289E5',
        ' 1.644056806467289066852135096352853491530E4',
        ' 3.390868480059991640235675479463287886081E1',
    ]], 'erf numerator, |x| < 7/8')
    array('erf_TD1', [mpf(s) for s in [
        '-3.005357030696532927149885530689529032152E11',
        '-1.342602283126282827411658673839982164042E11',
        '-2.777153893355340961288511024443668743399E10',
        '-3.483826391033531996955620074072768276974E9',
        '-2.906321047071299585682722511260895227921E8',
        '-1.653347985722154162439387878512427542691E7',
        '-6.245520581562848778466500301865173123136E5',
        '-1.402124304177498828590239373389110545142E4',
        '-1.209368072473510674493129989468348633579E2',
    ]], 'erf denominator, |x| < 7/8')
    # erf(z+1) = erf_const + P(z)/Q(z), -0.125 <= z <= 0
    array('erf_TN2', [mpf(s) for s in [
        '-4.088889697077485301010486931817357000235E1',
        ' 7.157046430681808553842307502826960051036E3',
        '-2.191561912574409865550015485451373731780E3',
        ' 2.180174916555316874988981177654057337219E3',
        ' 2.848578658049670668231333682379720943455E2',
        ' 1.630362490952512836762810462174798925274E2',
        ' 6.317712353961866974143739396865293596895E0',
        ' 2.450441034183492434655586496522857578066E1',
        ' 5.127662277706787664956025545897050896203E-1',
    ]], 'erf numerator, |x| near 1')
    array('erf_TD2', [mpf(s) for s in [
        ' 1.731026445926834008273768924015161048885E4',
        ' 1.209682239007990370796112604286048173750E4',
        ' 1.160950290217993641320602282462976163857E4',
        ' 5.394294645127126577825507169061355698157E3',
        ' 2.791239340533632669442158497532521776093E3',
        ' 8.989365571337319032943005387378993827684E2',
        ' 2.974016493766349409725385710897298069677E2',
        ' 6.148192754590376378740261072533527271947E1',
        ' 1.178502892490738445655468927408440847480E1',
    ]], 'erf denominator, |x| near 1')

    section('ERFC_SUBINTERVAL',
            'libquadmath erfq.c',
            '8 rational fits on [0.25, 1.125], step 0.125')
    # erfc sub-interval center points (exact dp)
    dp_array('erfc_x0', [0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0, 1.125],
             'erfc sub-interval centers')
    # erfc(x0) = Ca + Cb, Ca is exact dp, Cb is small DD correction
    array('erfc_Ca', [mpf(s) for s in [
        '0.723663330078125',
        '0.5958709716796875',
        '0.4794921875',
        '0.3767547607421875',
        '0.2888336181640625',
        '0.215911865234375',
        '0.15728759765625',
        '0.111602783203125',
    ]], 'erfc sub-interval Ca (exact dp)')
    array('erfc_Cb', [mpf(s) for s in [
        ' 1.0279753638067014931732235184287934646022E-5',
        ' 1.2118885490201676174914080878232469565953E-5',
        ' 7.9346869534623172533461080354712635484242E-6',
        ' 4.3570693945275513594941232097252997287766E-6',
        ' 1.0748182422368401062165408589222625794046E-5',
        ' 1.3073705765341685464282101150637224028267E-5',
        ' 1.1609394035130658779364917390740703933002E-5',
        ' 8.9850951672359304215530728365232161564636E-6',
    ]], 'erfc sub-interval Cb correction')

    # erfc sub-interval numerators (erfc(x+x0) = erfc(x0) + x*P(x)/Q(x))
    array('erfc_RN13', [mpf(s) for s in [
        '-2.353707097641280550282633036456457014829E3',
        ' 3.871159656228743599994116143079870279866E2',
        '-3.888105134258266192210485617504098426679E2',
        '-2.129998539120061668038806696199343094971E1',
        '-8.125462263594034672468446317145384108734E1',
        ' 8.151549093983505810118308635926270319660E0',
        '-5.033362032729207310462422357772568553670E0',
        '-4.253956621135136090295893547735851168471E-2',
        '-8.098602878463854789780108161581050357814E-2',
    ]], 'erfc numerator at x0=0.25')
    array('erfc_RD13', [mpf(s) for s in [
        ' 2.220448796306693503549505450626652881752E3',
        ' 1.899133258779578688791041599040951431383E2',
        ' 1.061906712284961110196427571557149268454E3',
        ' 7.497086072306967965180978101974566760042E1',
        ' 2.146796115662672795876463568170441327274E2',
        ' 1.120156008362573736664338015952284925592E1',
        ' 2.211014952075052616409845051695042741074E1',
        ' 6.469655675326150785692908453094054988938E-1',
    ]], 'erfc denominator at x0=0.25')
    array('erfc_RN14', [mpf(s) for s in [
        '-2.446164016404426277577283038988918202456E3',
        ' 6.718753324496563913392217011618096698140E2',
        '-4.581631138049836157425391886957389240794E2',
        '-2.382844088987092233033215402335026078208E1',
        '-7.119237852400600507927038680970936336458E1',
        ' 1.313609646108420136332418282286454287146E1',
        '-6.188608702082264389155862490056401365834E0',
        '-2.787116601106678287277373011101132659279E-2',
        '-2.230395570574153963203348263549700967918E-2',
    ]], 'erfc numerator at x0=0.375')
    array('erfc_RD14', [mpf(s) for s in [
        ' 2.495187439241869732696223349840963702875E3',
        ' 2.503549449872925580011284635695738412162E2',
        ' 1.159033560988895481698051531263861842461E3',
        ' 9.493751466542304491261487998684383688622E1',
        ' 2.276214929562354328261422263078480321204E2',
        ' 1.367697521219069280358984081407807931847E1',
        ' 2.276988395995528495055594829206582732682E1',
        ' 7.647745753648996559837591812375456641163E-1',
    ]], 'erfc denominator at x0=0.375')
    array('erfc_RN15', [mpf(s) for s in [
        '-2.624212418011181487924855581955853461925E3',
        ' 8.473828904647825181073831556439301342756E2',
        '-5.286207458628380765099405359607331669027E2',
        '-3.895781234155315729088407259045269652318E1',
        '-6.200857908065163618041240848728398496256E1',
        ' 1.469324610346924001393137895116129204737E1',
        '-6.961356525370658572800674953305625578903E0',
        ' 5.145724386641163809595512876629030548495E-3',
        ' 1.990253655948179713415957791776180406812E-2',
    ]], 'erfc numerator at x0=0.5')
    array('erfc_RD15', [mpf(s) for s in [
        ' 2.986190760847974943034021764693341524962E3',
        ' 5.288262758961073066335410218650047725985E2',
        ' 1.363649178071006978355113026427856008978E3',
        ' 1.921707975649915894241864988942255320833E2',
        ' 2.588651100651029023069013885900085533226E2',
        ' 2.628752920321455606558942309396855629459E1',
        ' 2.455649035885114308978333741080991380610E1',
        ' 1.378826653595128464383127836412100939126E0',
    ]], 'erfc denominator at x0=0.5')
    array('erfc_RN16', [mpf(s) for s in [
        '-2.347887943200680563784690094002722906820E3',
        ' 8.008590660692105004780722726421020136482E2',
        '-5.257363310384119728760181252132311447963E2',
        '-4.471737717857801230450290232600243795637E1',
        '-4.849540386452573306708795324759300320304E1',
        ' 1.140885264677134679275986782978655952843E1',
        '-6.731591085460269447926746876983786152300E0',
        ' 1.370831653033047440345050025876085121231E-1',
        ' 2.022958279982138755020825717073966576670E-2',
    ]], 'erfc numerator at x0=0.625')
    array('erfc_RD16', [mpf(s) for s in [
        ' 3.075166170024837215399323264868308087281E3',
        ' 8.730468942160798031608053127270430036627E2',
        ' 1.458472799166340479742581949088453244767E3',
        ' 3.230423687568019709453130785873540386217E2',
        ' 2.804009872719893612081109617983169474655E2',
        ' 4.465334221323222943418085830026979293091E1',
        ' 2.612723259683205928103787842214809134746E1',
        ' 2.341526751185244109722204018543276124997E0',
    ]], 'erfc denominator at x0=0.625')
    array('erfc_RN17', [mpf(s) for s in [
        '-1.767068734220277728233364375724380366826E3',
        ' 6.693746645665242832426891888805363898707E2',
        '-4.746224241837275958126060307406616817753E2',
        '-2.274160637728782675145666064841883803196E1',
        '-3.541232266140939050094370552538987982637E1',
        ' 6.988950514747052676394491563585179503865E0',
        '-5.807687216836540830881352383529281215100E0',
        ' 3.631915988567346438830283503729569443642E-1',
        '-1.488945487149634820537348176770282391202E-2',
    ]], 'erfc numerator at x0=0.75')
    array('erfc_RD17', [mpf(s) for s in [
        ' 2.748457523498150741964464942246913394647E3',
        ' 1.020213390713477686776037331757871252652E3',
        ' 1.388857635935432621972601695296561952738E3',
        ' 3.903363681143817750895999579637315491087E2',
        ' 2.784568344378139499217928969529219886578E2',
        ' 5.555800830216764702779238020065345401144E1',
        ' 2.646215470959050279430447295801291168941E1',
        ' 2.984905282103517497081766758550112011265E0',
    ]], 'erfc denominator at x0=0.75')
    array('erfc_RN18', [mpf(s) for s in [
        '-1.342044899087593397419622771847219619588E3',
        ' 6.127221294229172997509252330961641850598E2',
        '-4.519821356522291185621206350470820610727E2',
        ' 1.223275177825128732497510264197915160235E1',
        '-2.730789571382971355625020710543532867692E1',
        ' 4.045181204921538886880171727755445395862E0',
        '-4.925146477876592723401384464691452700539E0',
        ' 5.933878036611279244654299924101068088582E-1',
        '-5.557645435858916025452563379795159124753E-2',
    ]], 'erfc numerator at x0=0.875')
    array('erfc_RD18', [mpf(s) for s in [
        ' 2.557518000661700588758505116291983092951E3',
        ' 1.070171433382888994954602511991940418588E3',
        ' 1.344842834423493081054489613250688918709E3',
        ' 4.161144478449381901208660598266288188426E2',
        ' 2.763670252219855198052378138756906980422E2',
        ' 5.998153487868943708236273854747564557632E1',
        ' 2.657695108438628847733050476209037025318E1',
        ' 3.252140524394421868923289114410336976512E0',
    ]], 'erfc denominator at x0=0.875')
    array('erfc_RN19', [mpf(s) for s in [
        '-1.139180936454157193495882956565663294826E3',
        ' 6.134903129086899737514712477207945973616E2',
        '-4.628909024715329562325555164720732868263E2',
        ' 4.165702387210732352564932347500364010833E1',
        '-2.286979913515229747204101330405771801610E1',
        ' 1.870695256449872743066783202326943667722E0',
        '-4.177486601273105752879868187237000032364E0',
        ' 7.533980372789646140112424811291782526263E-1',
        '-8.629945436917752003058064731308767664446E-2',
    ]], 'erfc numerator at x0=1.0')
    array('erfc_RD19', [mpf(s) for s in [
        ' 2.744303447981132701432716278363418643778E3',
        ' 1.266396359526187065222528050591302171471E3',
        ' 1.466739461422073351497972255511919814273E3',
        ' 4.868710570759693955597496520298058147162E2',
        ' 2.993694301559756046478189634131722579643E2',
        ' 6.868976819510254139741559102693828237440E1',
        ' 2.801505816247677193480190483913753613630E1',
        ' 3.604439909194350263552750347742663954481E0',
    ]], 'erfc denominator at x0=1.0')
    array('erfc_RN20', [mpf(s) for s in [
        '-9.652706916457973956366721379612508047640E2',
        ' 5.577066396050932776683469951773643880634E2',
        '-4.406335508848496713572223098693575485978E2',
        ' 5.202893466490242733570232680736966655434E1',
        '-1.931311847665757913322495948705563937159E1',
        '-9.364318268748287664267341457164918090611E-2',
        '-3.306390351286352764891355375882586201069E0',
        ' 7.573806045289044647727613003096916516475E-1',
        '-9.611744011489092894027478899545635991213E-2',
    ]], 'erfc numerator at x0=1.125')
    array('erfc_RD20', [mpf(s) for s in [
        ' 3.032829629520142564106649167182428189014E3',
        ' 1.659648470721967719961167083684972196891E3',
        ' 1.703545128657284619402511356932569292535E3',
        ' 6.393465677731598872500200253155257708763E2',
        ' 3.489131397281030947405287112726059221934E2',
        ' 8.848641738570783406484348434387611713070E1',
        ' 3.132269062552392974833215844236160958502E1',
        ' 4.430131663290563523933419966185230513168E0',
    ]], 'erfc denominator at x0=1.125')

    section('ERFC_ASYMPTOTIC',
            'libquadmath erfq.c',
            'erfc(1/x) = (1/x)*exp(-1/x^2 - 0.5625 + R(1/x^2)), 8 subintervals')
    # erfc asymptotic: erfc(1/x) = (1/x)*exp(-1/x^2 - 0.5625 + R(1/x^2))
    # 8 sub-intervals in 1/x, ordered by i = int(8/x): 0=RNr1, ..., 7=RNr8
    array('erfc_AN1', [mpf(s) for s in [
        '-4.250780883202361946697751475473042685782E-8',
        '-5.375777053288612282487696975623206383019E-6',
        '-2.573645949220896816208565944117382460452E-4',
        '-6.199032928113542080263152610799113086319E-3',
        '-8.262721198693404060380104048479916247786E-2',
        '-6.242615227257324746371284637695778043982E-1',
        '-2.609874739199595400225113299437099626386E0',
        '-5.581967563336676737146358534602770006970E0',
        '-5.124398923356022609707490956634280573882E0',
        '-1.290865243944292370661544030414667556649E0',
    ]], 'erfc asym numerator, 1/128 <= 1/x < 1/8')
    array('erfc_AD1', [mpf(s) for s in [
        ' 4.308976661749509034845251315983612976224E-6',
        ' 3.265390126432780184125233455960049294580E-4',
        ' 9.811328839187040701901866531796570418691E-3',
        ' 1.511222515036021033410078631914783519649E-1',
        ' 1.289264341917429958858379585970225092274E0',
        ' 6.147640356182230769548007536914983522270E0',
        ' 1.573966871337739784518246317003956180750E1',
        ' 1.955534123435095067199574045529218238263E1',
        ' 9.472613121363135472247929109615785855865E0',
    ]], 'erfc asym denominator, 1/128 <= 1/x < 1/8')
    array('erfc_AN2', [mpf(s) for s in [
        '-2.638914383420287212401687401284326363787E-8',
        '-3.479198370260633977258201271399116766619E-6',
        '-1.783985295335697686382487087502222519983E-4',
        '-4.777876933122576014266349277217559356276E-3',
        '-7.450634738987325004070761301045014986520E-2',
        '-7.068318854874733315971973707247467326619E-1',
        '-4.113919921935944795764071670806867038732E0',
        '-1.440447573226906222417767283691888875082E1',
        '-2.883484031530718428417168042141288943905E1',
        '-2.990886974328476387277797361464279931446E1',
        '-1.325283914915104866248279787536128997331E1',
        '-1.572436106228070195510230310658206154374E0',
    ]], 'erfc asym numerator, 1/8 <= 1/x < 1/4')
    array('erfc_AD2', [mpf(s) for s in [
        ' 2.675042728136731923554119302571867799673E-6',
        ' 2.170997868451812708585443282998329996268E-4',
        ' 7.249969752687540289422684951196241427445E-3',
        ' 1.302040375859768674620410563307838448508E-1',
        ' 1.380202483082910888897654537144485285549E0',
        ' 8.926594113174165352623847870299170069350E0',
        ' 3.521089584782616472372909095331572607185E1',
        ' 8.233547427533181375185259050330809105570E1',
        ' 1.072971579885803033079469639073292840135E2',
        ' 6.943803113337964469736022094105143158033E1',
        ' 1.775695341031607738233608307835017282662E1',
    ]], 'erfc asym denominator, 1/8 <= 1/x < 1/4')
    array('erfc_AN3', [mpf(s) for s in [
        '-1.952401126551202208698629992497306292987E-6',
        '-2.130881743066372952515162564941682716125E-4',
        '-8.376493958090190943737529486107282224387E-3',
        '-1.650592646560987700661598877522831234791E-1',
        '-1.839290818933317338111364667708678163199E0',
        '-1.216278715570882422410442318517814388470E1',
        '-4.818759344462360427612133632533779091386E1',
        '-1.120994661297476876804405329172164436784E2',
        '-1.452850765662319264191141091859300126931E2',
        '-9.485207851128957108648038238656777241333E1',
        '-2.563663855025796641216191848818620020073E1',
        '-1.787995944187565676837847610706317833247E0',
    ]], 'erfc asym numerator, 1/4 <= 1/x < 3/8')
    array('erfc_AD3', [mpf(s) for s in [
        ' 1.979130686770349481460559711878399476903E-4',
        ' 1.156941716128488266238105813374635099057E-2',
        ' 2.752657634309886336431266395637285974292E-1',
        ' 3.482245457248318787349778336603569327521E0',
        ' 2.569347069372696358578399521203959253162E1',
        ' 1.142279000180457419740314694631879921561E2',
        ' 3.056503977190564294341422623108332700840E2',
        ' 4.780844020923794821656358157128719184422E2',
        ' 4.105972727212554277496256802312730410518E2',
        ' 1.724072188063746970865027817017067646246E2',
        ' 2.815939183464818198705278118326590370435E1',
    ]], 'erfc asym denominator, 1/4 <= 1/x < 3/8')
    array('erfc_AN4', [mpf(s) for s in [
        ' 3.258530712024527835089319075288494524465E-3',
        ' 2.987056016877277929720231688689431056567E-1',
        ' 8.738729089340199750734409156830371528862E0',
        ' 1.207211160148647782396337792426311125923E2',
        ' 8.997558632489032902250523945248208224445E2',
        ' 3.798025197699757225978410230530640879762E3',
        ' 9.113203668683080975637043118209210146846E3',
        ' 1.203285891339933238608683715194034900149E4',
        ' 8.100647057919140328536743641735339740855E3',
        ' 2.383888249907144945837976899822927411769E3',
        ' 2.127493573166454249221983582495245662319E2',
    ]], 'erfc asym numerator, 3/8 <= 1/x < 1/2')
    array('erfc_AD4', [mpf(s) for s in [
        '-3.303141981514540274165450687270180479586E-1',
        '-1.353768629363605300707949368917687066724E1',
        '-2.206127630303621521950193783894598987033E2',
        '-1.861800338758066696514480386180875607204E3',
        '-8.889048775872605708249140016201753255599E3',
        '-2.465888106627948210478692168261494857089E4',
        '-3.934642211710774494879042116768390014289E4',
        '-3.455077258242252974937480623730228841003E4',
        '-1.524083977439690284820586063729912653196E4',
        '-2.810541887397984804237552337349093953857E3',
        '-1.343929553541159933824901621702567066156E2',
    ]], 'erfc asym denominator, 3/8 <= 1/x < 1/2')
    array('erfc_AN5', [mpf(s) for s in [
        '-3.332258927455285458355550878136506961608E-3',
        '-2.697100758900280402659586595884478660721E-1',
        '-6.083328551139621521416618424949137195536E0',
        '-6.119863528983308012970821226810162441263E1',
        '-3.176535282475593173248810678636522589861E2',
        '-8.933395175080560925809992467187963260693E2',
        '-1.360019508488475978060917477620199499560E3',
        '-1.075075579828188621541398761300910213280E3',
        '-4.017346561586014822824459436695197089916E2',
        '-5.857581368145266249509589726077645791341E1',
        '-2.077715925587834606379119585995758954399E0',
    ]], 'erfc asym numerator, 1/2 <= 1/x < 5/8')
    array('erfc_AD5', [mpf(s) for s in [
        ' 3.377879570417399341550710467744693125385E-1',
        ' 1.021963322742390735430008860602594456187E1',
        ' 1.200847646592942095192766255154827011939E2',
        ' 7.118915528142927104078182863387116942836E2',
        ' 2.318159380062066469386544552429625026238E3',
        ' 4.238729853534009221025582008928765281620E3',
        ' 4.279114907284825886266493994833515580782E3',
        ' 2.257277186663261531053293222591851737504E3',
        ' 5.570475501285054293371908382916063822957E2',
        ' 5.142189243856288981145786492585432443560E1',
    ]], 'erfc asym denominator, 1/2 <= 1/x < 5/8')
    array('erfc_AN6', [mpf(s) for s in [
        ' 1.642076876176834390623842732352935761108E0',
        ' 1.207150003611117689000664385596211076662E2',
        ' 2.119260779316389904742873816462800103939E3',
        ' 1.562942227734663441801452930916044224174E4',
        ' 5.656779189549710079988084081145693580479E4',
        ' 1.052166241021481691922831746350942786299E5',
        ' 9.949798524786000595621602790068349165758E4',
        ' 4.491790734080265043407035220188849562856E4',
        ' 8.377074098301530326270432059434791287601E3',
        ' 4.506934806567986810091824791963991057083E2',
    ]], 'erfc asym numerator, 5/8 <= 1/x < 3/4')
    array('erfc_AD6', [mpf(s) for s in [
        '-1.664557643928263091879301304019826629067E2',
        '-3.800035902507656624590531122291160668452E3',
        '-3.277028191591734928360050685359277076056E4',
        '-1.381359471502885446400589109566587443987E5',
        '-3.082204287382581873532528989283748656546E5',
        '-3.691071488256738343008271448234631037095E5',
        '-2.300482443038349815750714219117566715043E5',
        '-6.873955300927636236692803579555752171530E4',
        '-8.262158817978334142081581542749986845399E3',
        '-2.517122254384430859629423488157361983661E2',
    ]], 'erfc asym denominator, 5/8 <= 1/x < 3/4')
    array('erfc_AN7', [mpf(s) for s in [
        ' 1.686222193385987690785945787708644476545E1',
        ' 1.178224543567604215602418571310612066594E3',
        ' 1.764550584290149466653899886088166091093E4',
        ' 1.073758321890334822002849369898232811561E5',
        ' 3.132840749205943137619839114451290324371E5',
        ' 4.607864939974100224615527007793867585915E5',
        ' 3.389781820105852303125270837910972384510E5',
        ' 1.174042187110565202875011358512564753399E5',
        ' 1.660013606011167144046604892622504338313E4',
        ' 6.700393957480661937695573729183733234400E2',
    ]], 'erfc asym numerator, 3/4 <= 1/x < 7/8')
    array('erfc_AD7', [mpf(s) for s in [
        '-1.709305024718358874701575813642933561169E3',
        '-3.280033887481333199580464617020514788369E4',
        '-2.345284228022521885093072363418750835214E5',
        '-8.086758123097763971926711729242327554917E5',
        '-1.456900414510108718402423999575992450138E6',
        '-1.391654264881255068392389037292702041855E6',
        '-6.842360801869939983674527468509852583855E5',
        '-1.597430214446573566179675395199807533371E5',
        '-1.488876130609876681421645314851760773480E4',
        '-3.511762950935060301403599443436465645703E2',
    ]], 'erfc asym denominator, 3/4 <= 1/x < 7/8')
    array('erfc_AN8', [mpf(s) for s in [
        ' 3.587451489255356250759834295199296936784E1',
        ' 5.406249749087340431871378009874875889602E2',
        ' 2.931301290625250886238822286506381194157E3',
        ' 7.359254185241795584113047248898753470923E3',
        ' 9.201031849810636104112101947312492532314E3',
        ' 5.749697096193191467751650366613289284777E3',
        ' 1.710415234419860825710780802678697889231E3',
        ' 2.150753982543378580859546706243022719599E2',
        ' 8.740953582272147335100537849981160931197E0',
        ' 4.876422978828717219629814794707963640913E-2',
    ]], 'erfc asym numerator, 7/8 <= 1/x < 1')
    array('erfc_AD8', [mpf(s) for s in [
        ' 6.358593134096908350929496535931630140282E1',
        ' 9.900253816552450073757174323424051765523E2',
        ' 5.642928777856801020545245437089490805186E3',
        ' 1.524195375199570868195152698617273739609E4',
        ' 2.113829644500006749947332935305800887345E4',
        ' 1.526438562626465706267943737310282977138E4',
        ' 5.561370922149241457131421914140039411782E3',
        ' 9.394035530179705051609070428036834496942E2',
        ' 6.147019596150394577984175188032707343615E1',
    ]], 'erfc asym denominator, 7/8 <= 1/x < 1')

    section('EXP2',
            'in-house Taylor',
            'exp2 coefficients (ln2)^k/k!, k=0..15; input clamps; 257-entry 2^(k/256) table')
    # --- exp2 ---
    # Degree 15. The DD exp2 kernel only needs a short prefix of these (the
    # exp2_table lookup below leaves a residue |r| <= 1/512); the full-degree
    # list is kept for the TD exp path.
    array_td('exp2_coefs', gen_exp2_coefs(16),
             'exp2: c[k] = (ln2)^k / k!, k=0..15. TD (~159 bits) for the '
             'TD exp path; the _hi/_lo pair alone matches the prior DD '
             'values exactly (same to_dd decomposition).')

    # exp2 lookup table: T[k] = 2^((k-128)/256) as TD, k=0..256.
    array_td('exp2_table', gen_exp2_table(128),
             ('exp2 table: T[k] = 2^((k-128)/256) as TD, k=0..256. Combined with '
              'a small-r Taylor on the residue |r| <= 1/512 (degree 9 suffices; '
              'next term is (ln2/512)^10 / 10! ~ 6e-36 << ulp_dd), this replaces '
              'the divide-by-8 + degree-15 + cube-three-times reconstruction. '
              'The _lo2 third limb lifts the table to TD precision for the '
              'cexpm1 Re path.'))
    # exp2_min is extended below -1022 so the exp2 kernel can produce
    # subnormal-range outputs instead of flushing to zero at the binade edge.
    groups.append(dict(kind='exp2_clamp', comment=(
        'exp2 input clamps. The smallest positive subnormal double is '
        '2^-1074, so any x < -1074 yields a correctly-rounded zero via '
        'ldexp(.) in exp2_kernel. We set the lower clamp a few steps '
        'below -1074 for nearbyint rounding headroom and to avoid any '
        'concern about int-cast of pathological inputs. Subnormal '
        'outputs have only single-double precision.'),
                       min=-1080.0, max=1023.9999999999998))

    # --- exp Cody-Waite ln(2) split ---
    # cw1 carries a 33-bit mantissa (low 20 bits of ln2's double form
    # masked off) so n*cw1 is exact in double for |n| < 2^20, far above
    # any |n| exp ever sees (<= ~1025). cw2 and cw3 are the 53-bit
    # residuals of ln2 - cw1. The three-piece split gives r = x - n*ln2
    # ~160 bits of working precision, eliminating the cancellation-driven
    # ~220-ulp tail seen when reducing via a DD product.
    _ln2 = log(mpf(2))
    _ln2_d = float(_ln2)
    _ln2_bits = _double_bits(_ln2_d)
    _cw1 = _bits_double(_ln2_bits & ~((1 << 20) - 1))
    _cw2 = float(_ln2 - mpf(_cw1))
    _cw3 = float(_ln2 - mpf(_cw1) - mpf(_cw2))
    _cw4 = float(_ln2 - mpf(_cw1) - mpf(_cw2) - mpf(_cw3))
    groups.append(dict(kind='cw4', name='ln2_cw',
                       v1=_cw1, v2=_cw2, v3=_cw3, v4=_cw4,
                       comment=('Cody-Waite split of ln(2) for exp_full range '
                                'reduction: cw1 is 33-bit, cw2+cw3 carry the '
                                'DD residual (~139 bits); cw4 extends to ~192 '
                                'bits for the TD exp path.')))

    # --- exp input clamps ---
    # exp(709.78...) = 2^1024 overflows; exp(-745.13...) underflows to 0.
    # exp_max leaves one ulp of headroom; exp_min is set several units
    # below the underflow edge so the subnormal tail is reached through
    # the kernel rather than the short-circuit.
    groups.append(dict(kind='exp_clamp',
                       comment=("exp input clamps: exp_max just under the "
                                "overflow edge, exp_min past the underflow "
                                "edge so subnormals go through the kernel."),
                       min=-750.0, max=709.78271289338397))

    section('LOG2',
            'in-house Taylor (atanh-of-u)',
            'narrow/wide c[k]=2/((2k+1) ln2) + 32-entry value table')
    # --- log2 ---
    array('log2_narrow', gen_log2_coefs(7),
          'log2 narrow: c[k] = 2/((2k+1)*ln2)')
    # log2_wide degree bumped from 8 to 10 (9 → 11 coefs) so the wide
    # path covers the full |u| region around the log2 table centers
    # without losing Taylor-truncation headroom.
    array('log2_wide', gen_log2_coefs(11),
          'log2 wide: c[k] = 2/((2k+1)*ln2), k=0..10')

    section('EXPM1_LOG1P',
            'in-house Taylor',
            'Taylor-direct series for |x| below the cancellation-free region')
    # --- expm1 / log1p (Taylor-direct, for |x| below the threshold where
    #     exp(x)-1 / log(1+x) would cancel) ---
    array('expm1_taylor', gen_expm1_taylor(25),
          'expm1(x)/x Taylor: c[k] = 1/(k+1)!')
    array('log1p_taylor', gen_log1p_taylor(18),
          'log1p narrow: c[k] = 2/(2k+1) for t = y/(2+y) expansion')

    # log2 table
    centers, values = gen_log2_table(32)
    dp_array('log2_centers', centers, 'log2 lookup centers')
    array('log2_values', values, 'log2 lookup values')
    dp_array('log2_values_extra', gen_log2_values_extra(32),
             ('log2 lookup values: third-limb residual = log2(center) - '
              '(hi + lo), rounded to a double. Used by pow_full to carry '
              'log2(m) as a triple-double so that y*log2(m) retains accuracy '
              'proportional to |y|*ulp_dd instead of |y|*|log2(x)|*ulp_dd. '
              'log2_full / log2_kernel ignore this array.'))

    section('TRIG',
            'in-house Taylor',
            'sin/cos kernel Taylor coefficients for reduced |r| < pi/4')
    # --- trig ---
    array_td('sin_taylor', gen_sin_taylor(13),
             'sin(x)/x Taylor: c[k] = (-1)^k / (2k+1)!. TD (~159 bits) for '
             'the TD sincos path; the _hi/_lo pair matches the prior DD '
             'values exactly.')
    array_td('cos_taylor', gen_cos_taylor(13),
             'cos(x) Taylor: c[k] = (-1)^k / (2k)!. TD (~159 bits) for the '
             'TD sincos path; the _hi/_lo pair matches the prior DD values '
             'exactly.')

    section('HYPERBOLIC',
            'in-house Taylor',
            'sinh / asinh / atanh Taylor series for small |x|')
    # --- hyperbolic ---
    array('sinh_taylor', gen_sinh_taylor(13),
          'sinh(x)/x Taylor: c[k] = 1/(2k+1)!')
    array('asinh_taylor', gen_asinh_taylor(15),
          'asinh(x)/x Taylor: c[k] = (-1)^k(2k)!/(4^k(k!)^2(2k+1))')
    array('atanh_taylor', gen_atanh_taylor(15),
          'atanh(x)/x Taylor: c[k] = 1/(2k+1)')

    section('ATAN',
            'libquadmath atanq.c (table) + mpmath (entries)',
            '87-entry arctan(k/8) table + Remez rational for |t| <= 3/32')
    # --- atan: table lookup + rational polynomial (from libquadmath atanq.c) ---
    # arctan(k/8), k = 0..85, plus pi/2 at index 86.
    # Cutover to the `t = -1/|x|` branch is at |x| = 32/3 so that worst-case
    # |t| = 3/32 = 0.09375 stays at the rational's fitted edge.
    from mpmath import atan as mpatan
    atan_tbl = [mpatan(mpf(k) / 8) for k in range(86)] + [pi / 2]
    array('atan_table', atan_tbl,
          'arctan(k/8), k=0..85, plus pi/2 (87 entries)')

    # arctan(t) = t + t^3 * P(t^2) / Q(t^2),  |t| <= 0.09375
    array('atan_P', [mpf(s) for s in [
        '-4.283708356338736809269381409828726405572E1',
        '-8.636132499244548540964557273544599863825E1',
        '-5.713554848244551350855604111031839613216E1',
        '-1.371405711877433266573835355036413750118E1',
        '-8.638214309119210906997318946650189640184E-1',
    ]], 'atan P(t^2) numerator, 5 coefficients')
    array('atan_Q', [mpf(s) for s in [
        ' 1.285112506901621042780814422948906537959E2',
        ' 3.361907253914337187957855834229672347089E2',
        ' 3.180448303864130128268191635189365331680E2',
        ' 1.307244136980865800160844625025280344686E2',
        ' 2.173623741810414221251136181221172551416E1',
    ]], 'atan Q(t^2) denominator (monic), 5 coefficients')

    section('ASIN',
            'libquadmath asinq.c',
            'two rational fits: |x|<0.5 and |x-0.5625|<0.0625')
    # --- asin: piecewise rational (from libquadmath asinq.c) ---
    # asin(x) = x + x*x^2*pS(x^2)/qS(x^2),  |x| < 0.5
    array('asin_pS', [mpf(s) for s in [
        '-8.358099012470680544198472400254596543711E2',
        ' 3.674973957689619490312782828051860366493E3',
        '-6.730729094812979665807581609853656623219E3',
        ' 6.643843795209060298375552684423454077633E3',
        '-3.817341990928606692235481812252049415993E3',
        ' 1.284635388402653715636722822195716476156E3',
        '-2.410736125231549204856567737329112037867E2',
        ' 2.219191969382402856557594215833622156220E1',
        '-7.249056260830627156600112195061001036533E-1',
        ' 1.055923570937755300061509030361395604448E-3',
    ]], 'asin P(x^2) for |x|<0.5, 10 coefficients')
    array('asin_qS', [mpf(s) for s in [
        '-5.014859407482408326519083440151745519205E3',
        ' 2.430653047950480068881028451580393430537E4',
        '-4.997904737193653607449250593976069726962E4',
        ' 5.675712336110456923807959930107347511086E4',
        '-3.881523118339661268482937768522572588022E4',
        ' 1.634202194895541569749717032234510811216E4',
        '-4.151452662440709301601820849901296953752E3',
        ' 5.956050864057192019085175976175695342168E2',
        '-4.175375777334867025769346564600396877176E1',
    ]], 'asin Q(x^2) for |x|<0.5 (monic), 9 coefficients')

    # asin(0.5625 + t) = asin(0.5625) + t*rS(t)/sS(t),  |t| < 0.0625
    from mpmath import asin as mpasin
    scalar('asinr5625', mpasin(mpf('0.5625')), 'asin(0.5625)')
    array('asin_rS', [mpf(s) for s in [
        '-5.619049346208901520945464704848780243887E0',
        ' 4.460504162777731472539175700169871920352E1',
        '-1.317669505315409261479577040530751477488E2',
        ' 1.626532582423661989632442410808596009227E2',
        '-3.144806644195158614904369445440583873264E1',
        '-9.806674443470740708765165604769099559553E1',
        ' 5.708468492052010816555762842394927806920E1',
        ' 1.396540499232262112248553357962639431922E1',
        '-1.126243289311910363001762058295832610344E1',
        '-4.956179821329901954211277873774472383512E-1',
        ' 3.313227657082367169241333738391762525780E-1',
    ]], 'asin R(t) centered at 0.5625, 11 coefficients')
    array('asin_sS', [mpf(s) for s in [
        '-4.645814742084009935700221277307007679325E0',
        ' 3.879074822457694323970438316317961918430E1',
        '-1.221986588013474694623973554726201001066E2',
        ' 1.658821150347718105012079876756201905822E2',
        '-4.804379630977558197953176474426239748977E1',
        '-1.004296417397316948114344573811562952793E2',
        ' 7.530281592861320234941101403870010111138E1',
        ' 1.270735595411673647119592092304357226607E1',
        '-1.815144839646376500705105967064792930282E1',
        '-7.821597334910963922204235247786840828217E-2',
    ]], 'asin S(t) centered at 0.5625 (monic), 10 coefficients')

    section('GAMMA_STIRLING',
            'in-house (mpmath Bernoulli numbers)',
            'Stirling asymptotic expansion for large-x tgamma/lgamma')
    # --- gamma ---
    array('stirling_coefs', gen_stirling_coefs(13),
          'Stirling: c[k] = B_{2k}/(2k*(2k-1)), k=1..13')

    section('LGAMMA_PIECEWISE',
            'libquadmath lgammaq.c + mpmath (reference values)',
            '14 rational pieces covering [0.875, 13.5] + minimum x0')
    # --- lgamma piecewise rational approximation (from libquadmath lgammaq.c) ---
    # lgamma minimum: x0 where digamma(x0)=0, y0 = lgamma(x0)
    x0 = findroot(digamma, mpf('1.46'))
    scalar('lgam_x0', x0, 'lgamma minimum location x0')
    scalar('lgam_y0', log(mpgamma(x0)), 'lgamma(x0) = y0')

    # lgamma reference values — computed from mpmath for full precision
    scalar('lgam1r25', log(mpgamma(mpf('1.25'))), 'lgamma(1.25)')
    scalar('lgam1r75', log(mpgamma(mpf('1.75'))), 'lgamma(1.75)')
    scalar('lgam2r5', log(mpgamma(mpf('2.5'))), 'lgamma(2.5)')
    for n in range(3, 14):
        scalar(f'lgam{n}', log(factorial(n - 1)),
               f'lgamma({n}) = ln({n-1}!)')

    # lgamma(x+1) = x*P(x)/Q(x), 0 <= x <= 0.125 (1.0 <= x+1 <= 1.125)
    array('lgam_RN1', [mpf(s) for s in [
        '-9.987560186094800756471055681088744738818E3',
        '-2.506039379419574361949680225279376329742E4',
        '-1.386770737662176516403363873617457652991E4',
        ' 1.439445846078103202928677244188837130744E4',
        ' 2.159612048879650471489449668295139990693E4',
        ' 1.047439813638144485276023138173676047079E4',
        ' 2.250316398054332592560412486630769139961E3',
        ' 1.958510425467720733041971651126443864041E2',
        ' 4.516830313569454663374271993200291219855E0',
    ]], 'lgamma P(x) for [1, 1.125]')
    array('lgam_RD1', [mpf(s) for s in [
        ' 1.730299573175751778863269333703788214547E4',
        ' 6.807080914851328611903744668028014678148E4',
        ' 1.090071629101496938655806063184092302439E5',
        ' 9.124354356415154289343303999616003884080E4',
        ' 4.262071638655772404431164427024003253954E4',
        ' 1.096981664067373953673982635805821283581E4',
        ' 1.431229503796575892151252708527595787588E3',
        ' 7.734110684303689320830401788262295992921E1',
    ]], 'lgamma Q(x) for [1, 1.125]')

    # lgamma(x+1) = x*P(x)/Q(x), -0.125 <= x <= 0 (0.875 <= x+1 <= 1.0)
    array('lgam_RNr9', [mpf(s) for s in [
        ' 4.441379198241760069548832023257571176884E5',
        ' 1.273072988367176540909122090089580368732E6',
        ' 9.732422305818501557502584486510048387724E5',
        '-5.040539994443998275271644292272870348684E5',
        '-1.208719055525609446357448132109723786736E6',
        '-7.434275365370936547146540554419058907156E5',
        '-2.075642969983377738209203358199008185741E5',
        '-2.565534860781128618589288075109372218042E4',
        '-1.032901669542994124131223797515913955938E3',
    ]], 'lgamma P(x) for [0.875, 1.0]')
    array('lgam_RDr9', [mpf(s) for s in [
        '-7.694488331323118759486182246005193998007E5',
        '-3.301918855321234414232308938454112213751E6',
        '-5.856830900232338906742924836032279404702E6',
        '-5.540672519616151584486240871424021377540E6',
        '-3.006530901041386626148342989181721176919E6',
        '-9.350378280513062139466966374330795935163E5',
        '-1.566179100031063346901755685375732739511E5',
        '-1.205016539620260779274902967231510804992E4',
        '-2.724583156305709733221564484006088794284E2',
    ]], 'lgamma Q(x) for [0.875, 1.0]')

    # lgamma(x+1.25) = lgam1r25 + x*P(x)/Q(x), -0.125 <= x <= 0.125
    array('lgam_RN1r25', [mpf(s) for s in [
        '-9.054787275312026472896002240379580536760E4',
        '-8.685076892989927640126560802094680794471E4',
        ' 2.797898965448019916967849727279076547109E5',
        ' 6.175520827134342734546868356396008898299E5',
        ' 5.179626599589134831538516906517372619641E5',
        ' 2.253076616239043944538380039205558242161E5',
        ' 5.312653119599957228630544772499197307195E4',
        ' 6.434329437514083776052669599834938898255E3',
        ' 3.385414416983114598582554037612347549220E2',
        ' 4.907821957946273805080625052510832015792E0',
    ]], 'lgamma P(x) for [1.125, 1.375]')
    array('lgam_RD1r25', [mpf(s) for s in [
        ' 3.980939377333448005389084785896660309000E5',
        ' 1.429634893085231519692365775184490465542E6',
        ' 2.145438946455476062850151428438668234336E6',
        ' 1.743786661358280837020848127465970357893E6',
        ' 8.316364251289743923178092656080441655273E5',
        ' 2.355732939106812496699621491135458324294E5',
        ' 3.822267399625696880571810137601310855419E4',
        ' 3.228463206479133236028576845538387620856E3',
        ' 1.152133170470059555646301189220117965514E2',
    ]], 'lgamma Q(x) for [1.125, 1.375]')

    # lgamma(x0+z) = y0 + z^2*P(z)/Q(z), near minimum x0~1.4616
    array('lgam_RN1r5', [mpf(s) for s in [
        ' 6.827103657233705798067415468881313128066E5',
        ' 1.910041815932269464714909706705242148108E6',
        ' 2.194344176925978377083808566251427771951E6',
        ' 1.332921400100891472195055269688876427962E6',
        ' 4.589080973377307211815655093824787123508E5',
        ' 8.900334161263456942727083580232613796141E4',
        ' 9.053840838306019753209127312097612455236E3',
        ' 4.053367147553353374151852319743594873771E2',
        ' 5.040631576303952022968949605613514584950E0',
    ]], 'lgamma P(z) near minimum x0')
    array('lgam_RD1r5', [mpf(s) for s in [
        ' 1.411036368843183477558773688484699813355E6',
        ' 4.378121767236251950226362443134306184849E6',
        ' 5.682322855631723455425929877581697918168E6',
        ' 3.999065731556977782435009349967042222375E6',
        ' 1.653651390456781293163585493620758410333E6',
        ' 4.067774359067489605179546964969435858311E5',
        ' 5.741463295366557346748361781768833633256E4',
        ' 4.226404539738182992856094681115746692030E3',
        ' 1.316980975410327975566999780608618774469E2',
    ]], 'lgamma Q(z) near minimum x0')

    # lgamma(x+1.75) = lgam1r75 + x*P(x)/Q(x), -0.125 <= x <= 0.125
    array('lgam_RN1r75', [mpf(s) for s in [
        '-5.221061693929833937710891646275798251513E7',
        '-2.052466337474314812817883030472496436993E8',
        '-2.952718275974940270675670705084125640069E8',
        '-2.132294039648116684922965964126389017840E8',
        '-8.554103077186505960591321962207519908489E7',
        '-1.940250901348870867323943119132071960050E7',
        '-2.379394147112756860769336400290402208435E6',
        '-1.384060879999526222029386539622255797389E5',
        '-2.698453601378319296159355612094598695530E3',
    ]], 'lgamma P(x) for [1.625, 1.875]')
    array('lgam_RD1r75', [mpf(s) for s in [
        '-2.109754689501705828789976311354395393605E8',
        '-5.036651829232895725959911504899241062286E8',
        '-4.954234699418689764943486770327295098084E8',
        '-2.589558042412676610775157783898195339410E8',
        '-7.731476117252958268044969614034776883031E7',
        '-1.316721702252481296030801191240867486965E7',
        '-1.201296501404876774861190604303728810836E6',
        '-5.007966406976106636109459072523610273928E4',
        '-6.155817990560743422008969155276229018209E2',
    ]], 'lgamma Q(x) for [1.625, 1.875]')

    # lgamma(x+2) = x*P(x)/Q(x), -0.125 <= x <= 0.375
    array('lgam_RN2', [mpf(s) for s in [
        '-3.716661929737318153526921358113793421524E9',
        '-1.138816715030710406922819131397532331321E10',
        '-1.421017419363526524544402598734013569950E10',
        '-9.510432842542519665483662502132010331451E9',
        '-3.747528562099410197957514973274474767329E9',
        '-8.923565763363912474488712255317033616626E8',
        '-1.261396653700237624185350402781338231697E8',
        '-9.918402520255661797735331317081425749014E6',
        '-3.753996255897143855113273724233104768831E5',
        '-4.778761333044147141559311805999540765612E3',
    ]], 'lgamma P(x) for [1.875, 2.375]')
    array('lgam_RD2', [mpf(s) for s in [
        '-8.790916836764308497770359421351673950111E9',
        '-2.023108608053212516399197678553737477486E10',
        '-1.958067901852022239294231785363504458367E10',
        '-1.035515043621003101254252481625188704529E10',
        '-3.253884432621336737640841276619272224476E9',
        '-6.186383531162456814954947669274235815544E8',
        '-6.932557847749518463038934953605969951466E7',
        '-4.240731768287359608773351626528479703758E6',
        '-1.197343995089189188078944689846348116630E5',
        '-1.004622911670588064824904487064114090920E3',
    ]], 'lgamma Q(x) for [1.875, 2.375]')

    # lgamma(x+2.5) = lgam2r5 + x*P(x)/Q(x), -0.125 <= x <= 0.25
    array('lgam_RN2r5', [mpf(s) for s in [
        '-4.676454313888335499356699817678862233205E9',
        '-9.361888347911187924389905984624216340639E9',
        '-7.695353600835685037920815799526540237703E9',
        '-3.364370100981509060441853085968900734521E9',
        '-8.449902011848163568670361316804900559863E8',
        '-1.225249050950801905108001246436783022179E8',
        '-9.732972931077110161639900388121650470926E6',
        '-3.695711763932153505623248207576425983573E5',
        '-4.717341584067827676530426007495274711306E3',
    ]], 'lgamma P(x) for [2.375, 2.75]')
    array('lgam_RD2r5', [mpf(s) for s in [
        '-6.650657966618993679456019224416926875619E9',
        '-1.099511409330635807899718829033488771623E10',
        '-7.482546968307837168164311101447116903148E9',
        '-2.702967190056506495988922973755870557217E9',
        '-5.570008176482922704972943389590409280950E8',
        '-6.536934032192792470926310043166993233231E7',
        '-4.101991193844953082400035444146067511725E6',
        '-1.174082735875715802334430481065526664020E5',
        '-9.932840389994157592102947657277692978511E2',
    ]], 'lgamma Q(x) for [2.375, 2.75]')

    # lgamma(x+3) = lgam3 + x*P(x)/Q(x), -0.25 <= x <= 0.5
    array('lgam_RN3', [mpf(s) for s in [
        '-4.813901815114776281494823863935820876670E11',
        '-8.425592975288250400493910291066881992620E11',
        '-6.228685507402467503655405482985516909157E11',
        '-2.531972054436786351403749276956707260499E11',
        '-6.170200796658926701311867484296426831687E10',
        '-9.211477458528156048231908798456365081135E9',
        '-8.251806236175037114064561038908691305583E8',
        '-4.147886355917831049939930101151160447495E7',
        '-1.010851868928346082547075956946476932162E6',
        '-8.333374463411801009783402800801201603736E3',
    ]], 'lgamma P(x) for [2.75, 3.5]')
    array('lgam_RD3', [mpf(s) for s in [
        '-5.216713843111675050627304523368029262450E11',
        '-8.014292925418308759369583419234079164391E11',
        '-5.180106858220030014546267824392678611990E11',
        '-1.830406975497439003897734969120997840011E11',
        '-3.845274631904879621945745960119924118925E10',
        '-4.891033385370523863288908070309417710903E9',
        '-3.670172254411328640353855768698287474282E8',
        '-1.505316381525727713026364396635522516989E7',
        '-2.856327162923716881454613540575964890347E5',
        '-1.622140448015769906847567212766206894547E3',
    ]], 'lgamma Q(x) for [2.75, 3.5]')

    # lgamma(x+4) = lgam4 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN4', [mpf(s) for s in [
        '-1.026583408246155508572442242188887829208E13',
        '-1.306476685384622809290193031208776258809E13',
        '-7.051088602207062164232806511992978915508E12',
        '-2.100849457735620004967624442027793656108E12',
        '-3.767473790774546963588549871673843260569E11',
        '-4.156387497364909963498394522336575984206E10',
        '-2.764021460668011732047778992419118757746E9',
        '-1.036617204107109779944986471142938641399E8',
        '-1.895730886640349026257780896972598305443E6',
        '-1.180509051468390914200720003907727988201E4',
    ]], 'lgamma P(x) for [3.5, 4.5]')
    array('lgam_RD4', [mpf(s) for s in [
        '-8.172669122056002077809119378047536240889E12',
        '-9.477592426087986751343695251801814226960E12',
        '-4.629448850139318158743900253637212801682E12',
        '-1.237965465892012573255370078308035272942E12',
        '-1.971624313506929845158062177061297598956E11',
        '-1.905434843346570533229942397763361493610E10',
        '-1.089409357680461419743730978512856675984E9',
        '-3.416703082301143192939774401370222822430E7',
        '-4.981791914177103793218433195857635265295E5',
        '-2.192507743896742751483055798411231453733E3',
    ]], 'lgamma Q(x) for [3.5, 4.5]')

    # lgamma(x+5) = lgam5 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN5', [mpf(s) for s in [
        ' 2.010952885441805899580403215533972172098E11',
        ' 1.916132681242540921354921906708215338584E11',
        ' 7.679102403710581712903937970163206882492E10',
        ' 1.680514903671382470108010973615268125169E10',
        ' 2.181011222911537259440775283277711588410E9',
        ' 1.705361119398837808244780667539728356096E8',
        ' 7.792391565652481864976147945997033946360E6',
        ' 1.910741381027985291688667214472560023819E5',
        ' 2.088138241893612679762260077783794329559E3',
        ' 6.330318119566998299106803922739066556550E0',
    ]], 'lgamma P(x) for [4.5, 5.5]')
    array('lgam_RD5', [mpf(s) for s in [
        ' 1.335189758138651840605141370223112376176E11',
        ' 1.174130445739492885895466097516530211283E11',
        ' 4.308006619274572338118732154886328519910E10',
        ' 8.547402888692578655814445003283720677468E9',
        ' 9.934628078575618309542580800421370730906E8',
        ' 6.847107420092173812998096295422311820672E7',
        ' 2.698552646016599923609773122139463150403E6',
        ' 5.526516251532464176412113632726150253215E4',
        ' 4.772343321713697385780533022595450486932E2',
    ]], 'lgamma Q(x) for [4.5, 5.5]')

    # lgamma(x+6) = lgam6 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN6', [mpf(s) for s in [
        '-3.538412754670746879119162116819571823643E13',
        '-2.613432593406849155765698121483394257148E13',
        '-8.020670732770461579558867891923784753062E12',
        '-1.322227822931250045347591780332435433420E12',
        '-1.262809382777272476572558806855377129513E11',
        '-7.015006277027660872284922325741197022467E9',
        '-2.149320689089020841076532186783055727299E8',
        '-3.167210585700002703820077565539658995316E6',
        '-1.576834867378554185210279285358586385266E4',
    ]], 'lgamma P(x) for [5.5, 6.5]')
    array('lgam_RD6', [mpf(s) for s in [
        '-2.073955870771283609792355579558899389085E13',
        '-1.421592856111673959642750863283919318175E13',
        '-4.012134994918353924219048850264207074949E12',
        '-6.013361045800992316498238470888523722431E11',
        '-5.145382510136622274784240527039643430628E10',
        '-2.510575820013409711678540476918249524123E9',
        '-6.564058379709759600836745035871373240904E7',
        '-7.861511116647120540275354855221373571536E5',
        '-2.821943442729620524365661338459579270561E3',
    ]], 'lgamma Q(x) for [5.5, 6.5]')

    # lgamma(x+7) = lgam7 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN7', [mpf(s) for s in [
        ' 2.065019306969459407636744543358209942213E11',
        ' 1.226919919023736909889724951708796532847E11',
        ' 2.996157990374348596472241776917953749106E10',
        ' 3.873001919306801037344727168434909521030E9',
        ' 2.841575255593761593270885753992732145094E8',
        ' 1.176342515359431913664715324652399565551E7',
        ' 2.558097039684188723597519300356028511547E5',
        ' 2.448525238332609439023786244782810774702E3',
        ' 6.460280377802030953041566617300902020435E0',
    ]], 'lgamma P(x) for [6.5, 7.5]')
    array('lgam_RD7', [mpf(s) for s in [
        ' 1.102646614598516998880874785339049304483E11',
        ' 6.099297512712715445879759589407189290040E10',
        ' 1.372898136289611312713283201112060238351E10',
        ' 1.615306270420293159907951633566635172343E9',
        ' 1.061114435798489135996614242842561967459E8',
        ' 3.845638971184305248268608902030718674691E6',
        ' 7.081730675423444975703917836972720495507E4',
        ' 5.423122582741398226693137276201344096370E2',
    ]], 'lgamma Q(x) for [6.5, 7.5]')

    # lgamma(x+8) = lgam8 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN8', [mpf(s) for s in [
        ' 6.600775438203423546565361176829139703289E11',
        ' 3.406361267593790705240802723914281025800E11',
        ' 7.222460928505293914746983300555538432830E10',
        ' 8.102984106025088123058747466840656458342E9',
        ' 5.157620015986282905232150979772409345927E8',
        ' 1.851445288272645829028129389609068641517E7',
        ' 3.489261702223124354745894067468953756656E5',
        ' 2.892095396706665774434217489775617756014E3',
        ' 6.596977510622195827183948478627058738034E0',
    ]], 'lgamma P(x) for [7.5, 8.5]')
    array('lgam_RD8', [mpf(s) for s in [
        ' 3.274776546520735414638114828622673016920E11',
        ' 1.581811207929065544043963828487733970107E11',
        ' 3.108725655667825188135393076860104546416E10',
        ' 3.193055010502912617128480163681842165730E9',
        ' 1.830871482669835106357529710116211541839E8',
        ' 5.790862854275238129848491555068073485086E6',
        ' 9.305213264307921522842678835618803553589E4',
        ' 6.216974105861848386918949336819572333622E2',
    ]], 'lgamma Q(x) for [7.5, 8.5]')

    # lgamma(x+9) = lgam9 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN9', [mpf(s) for s in [
        '-4.936332264202687973364500998984608306189E13',
        '-2.101372682623700967335206138517766274855E13',
        '-3.615893404644823888655732817505129444195E12',
        '-3.217104993800878891194322691860075472926E11',
        '-1.568465330337375725685439173603032921399E10',
        '-4.073317518162025744377629219101510217761E8',
        '-4.983232096406156139324846656819246974500E6',
        '-2.036280038903695980912289722995505277253E4',
    ]], 'lgamma P(x) for [8.5, 9.5]')
    array('lgam_RD9', [mpf(s) for s in [
        '-2.306006080437656357167128541231915480393E13',
        '-9.183606842453274924895648863832233799950E12',
        '-1.461857965935942962087907301194381010380E12',
        '-1.185728254682789754150068652663124298303E11',
        '-5.166285094703468567389566085480783070037E9',
        '-1.164573656694603024184768200787835094317E8',
        '-1.177343939483908678474886454113163527909E6',
        '-3.529391059783109732159524500029157638736E3',
    ]], 'lgamma Q(x) for [8.5, 9.5]')

    # lgamma(x+10) = lgam10 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN10', [mpf(s) for s in [
        '-1.239059737177249934158597996648808363783E14',
        '-4.725899566371458992365624673357356908719E13',
        '-7.283906268647083312042059082837754850808E12',
        '-5.802855515464011422171165179767478794637E11',
        '-2.532349691157548788382820303182745897298E10',
        '-5.884260178023777312587193693477072061820E8',
        '-6.437774864512125749845840472131829114906E6',
        '-2.350975266781548931856017239843273049384E4',
    ]], 'lgamma P(x) for [9.5, 10.5]')
    array('lgam_RD10', [mpf(s) for s in [
        '-5.502645997581822567468347817182347679552E13',
        '-1.970266640239849804162284805400136473801E13',
        '-2.819677689615038489384974042561531409392E12',
        '-2.056105863694742752589691183194061265094E11',
        '-8.053670086493258693186307810815819662078E9',
        '-1.632090155573373286153427982504851867131E8',
        '-1.483575879240631280658077826889223634921E6',
        '-4.002806669713232271615885826373550502510E3',
    ]], 'lgamma Q(x) for [9.5, 10.5]')

    # lgamma(x+11) = lgam11 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN11', [mpf(s) for s in [
        ' 2.446960438029415837384622675816736622795E11',
        ' 7.955444974446413315803799763901729640350E10',
        ' 1.030555327949159293591618473447420338444E10',
        ' 6.765022131195302709153994345470493334946E8',
        ' 2.361892792609204855279723576041468347494E7',
        ' 4.186623629779479136428005806072176490125E5',
        ' 3.202506022088912768601325534149383594049E3',
        ' 6.681356101133728289358838690666225691363E0',
    ]], 'lgamma P(x) for [10.5, 11.5]')
    array('lgam_RD11', [mpf(s) for s in [
        ' 1.040483786179428590683912396379079477432E11',
        ' 3.172251138489229497223696648369823779729E10',
        ' 3.806961885984850433709295832245848084614E9',
        ' 2.278070344022934913730015420611609620171E8',
        ' 7.089478198662651683977290023829391596481E6',
        ' 1.083246385105903533237139380509590158658E5',
        ' 6.744420991491385145885727942219463243597E2',
    ]], 'lgamma Q(x) for [10.5, 11.5]')

    # lgamma(x+12) = lgam12 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN12', [mpf(s) for s in [
        ' 4.709859662695606986110997348630997559137E11',
        ' 1.398713878079497115037857470168777995230E11',
        ' 1.654654931821564315970930093932954900867E10',
        ' 9.916279414876676861193649489207282144036E8',
        ' 3.159604070526036074112008954113411389879E7',
        ' 5.109099197547205212294747623977502492861E5',
        ' 3.563054878276102790183396740969279826988E3',
        ' 6.769610657004672719224614163196946862747E0',
    ]], 'lgamma P(x) for [11.5, 12.5]')
    array('lgam_RD12', [mpf(s) for s in [
        ' 1.928167007860968063912467318985802726613E11',
        ' 5.383198282277806237247492369072266389233E10',
        ' 5.915693215338294477444809323037871058363E9',
        ' 3.241438287570196713148310560147925781342E8',
        ' 9.236680081763754597872713592701048455890E6',
        ' 1.292246897881650919242713651166596478850E5',
        ' 7.366532445427159272584194816076600211171E2',
    ]], 'lgamma Q(x) for [11.5, 12.5]')

    # lgamma(x+13) = lgam13 + x*P(x)/Q(x), -0.5 <= x <= 0.5
    array('lgam_RN13', [mpf(s) for s in [
        ' 8.591478354823578150238226576156275285700E11',
        ' 2.347931159756482741018258864137297157668E11',
        ' 2.555408396679352028680662433943000804616E10',
        ' 1.408581709264464345480765758902967123937E9',
        ' 4.126759849752613822953004114044451046321E7',
        ' 6.133298899622688505854211579222889943778E5',
        ' 3.929248056293651597987893340755876578072E3',
        ' 6.850783280018706668924952057996075215223E0',
    ]], 'lgamma P(x) for [12.5, 13.5]')
    array('lgam_RD13', [mpf(s) for s in [
        ' 3.401225382297342302296607039352935541669E11',
        ' 8.756765276918037910363513243563234551784E10',
        ' 8.873913342866613213078554180987647243903E9',
        ' 4.483797255342763263361893016049310017973E8',
        ' 1.178186288833066430952276702931512870676E7',
        ' 1.519928623743264797939103740132278337476E5',
        ' 7.989298844938119228411117593338850892311E2',
    ]], 'lgamma Q(x) for [12.5, 13.5]')

    section('BESSEL',
            'libquadmath j0q.c / j1q.c (arrays) + mpmath (scalars)',
            'J0 / Y0 / J1 / Y1 rational fits + asymptotic phase constants')
    # --- Bessel functions (from libquadmath j0q.c / j1q.c) ---
    scalar_td('inv_sqrt2', 1 / sqrt(mpf(2)), '1/sqrt(2)')
    scalar('two_over_pi', 2 / pi, '2/pi')
    scalar('bessel_u0',
           mpf('-7.3804295108687225274343927948483016310862e-02'),
           'Y0 small-x constant')
    scalar_td('pi_quarter', pi / 4, 'pi/4')
    # No 3*pi/4 constant: bessel_hankel_phase never forms the angle x - 3pi/4.
    # It applies the exact identities sin(x - 3pi/4) = -(sin x + cos x)/sqrt(2),
    # cos(x - 3pi/4) = (sin x - cos x)/sqrt(2), so inv_sqrt2 is all it needs.

    j0_path = os.path.join(PROJECT_DIR, 'extern', 'libquadmath', 'math',
                           'j0q.c')
    j1_path = os.path.join(PROJECT_DIR, 'extern', 'libquadmath', 'math',
                           'j1q.c')
    j0_data = extract_float128_arrays(j0_path)
    j1_data = extract_float128_arrays(j1_path)

    for prefix, data in [('j0', j0_data), ('j1', j1_data)]:
        for name, vals in data.items():
            full_name = f'{prefix}_{name}'
            # j1q.c reuses J0/Y0 naming for J1/Y1 — rename
            if prefix == 'j1':
                full_name = full_name.replace('J0', 'J1').replace('Y0', 'Y1')
            array(full_name, vals,
                  f'Bessel {full_name} ({len(vals)} coefficients)')

    return groups


# =============================================================================
# Output: C++
# =============================================================================

def hx(v):
    # Lossless round-trip via IEEE-754 hex float (C++17+ literal syntax).
    return float(v).hex()


def write_cpp(groups, f):
    f.write("// ==========================================================================\n")
    f.write("// AUTO-GENERATED by codegen/gen_constants.py — do not edit manually.\n")
    f.write("// Regenerate: python3 codegen/gen_constants.py\n")
    f.write("// ==========================================================================\n")
    f.write("#pragma once\n\n")

    # --- Table of contents -------------------------------------------------
    sections = [g for g in groups if g['kind'] == 'section']
    if sections:
        f.write("// ==========================================================================\n")
        f.write("// Section index (search for `=== SECTION: <NAME> ===` to jump)\n")
        f.write("// --------------------------------------------------------------------------\n")
        name_w = max(len(s['name']) for s in sections)
        src_w = max(len(s['source']) for s in sections)
        for s in sections:
            f.write(f"//   {s['name']:<{name_w}}  {s['source']:<{src_w}}  {s['notes']}\n")
        f.write("// ==========================================================================\n\n")

    for g in groups:
        kind = g['kind']
        if kind == 'section':
            f.write("// ==========================================================================\n")
            f.write(f"// === SECTION: {g['name']} ===\n")
            f.write(f"// Source:  {g['source']}\n")
            if g['notes']:
                f.write(f"// Notes:   {g['notes']}\n")
            f.write("// ==========================================================================\n\n")
            continue
        if kind == 'scalar':
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double {g['name']}_hi = {hx(g['hi'])};\n")
            f.write(f"inline constexpr double {g['name']}_lo = {hx(g['lo'])};\n\n")

        elif kind == 'scalar_td':
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double {g['name']}_hi  = {hx(g['hi'])};\n")
            f.write(f"inline constexpr double {g['name']}_lo  = {hx(g['mid'])};\n")
            f.write(f"inline constexpr double {g['name']}_lo2 = {hx(g['lo'])};\n\n")

        elif kind == 'cw4':
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double {g['name']}1 = {hx(g['v1'])};\n")
            f.write(f"inline constexpr double {g['name']}2 = {hx(g['v2'])};\n")
            f.write(f"inline constexpr double {g['name']}3 = {hx(g['v3'])};\n")
            f.write(f"inline constexpr double {g['name']}4 = {hx(g['v4'])};\n\n")

        elif kind == 'exp2_clamp':
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double exp2_min = {hx(g['min'])};\n")
            f.write(f"inline constexpr double exp2_max = {hx(g['max'])};\n\n")

        elif kind == 'exp_clamp':
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double exp_max = {hx(g['max'])};\n")
            f.write(f"inline constexpr double exp_min = {hx(g['min'])};\n\n")

        elif kind == 'array':
            n = len(g['hi'])
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double {g['name']}_hi[{n}] = {{\n")
            for i in range(0, n, 2):
                vals = [hx(g['hi'][j]) for j in range(i, min(i+2, n))]
                end = "};" if i + 2 >= n else ","
                f.write(f"    {', '.join(vals)}{end}\n")
            f.write(f"inline constexpr double {g['name']}_lo[{n}] = {{\n")
            for i in range(0, n, 2):
                vals = [hx(g['lo'][j]) for j in range(i, min(i+2, n))]
                end = "};" if i + 2 >= n else ","
                f.write(f"    {', '.join(vals)}{end}\n")
            f.write("\n")

        elif kind == 'array_td':
            n = len(g['hi'])
            f.write(f"// {g['comment']}\n")
            for suffix, data in (('_hi', g['hi']), ('_lo', g['mid']),
                                 ('_lo2', g['lo'])):
                f.write(f"inline constexpr double {g['name']}{suffix}[{n}] = {{\n")
                for i in range(0, n, 2):
                    vals = [hx(data[j]) for j in range(i, min(i+2, n))]
                    end = "};" if i + 2 >= n else ","
                    f.write(f"    {', '.join(vals)}{end}\n")
            f.write("\n")

        elif kind == 'dp_array':
            vals = g['values']
            n = len(vals)
            f.write(f"// {g['comment']}\n")
            f.write(f"inline constexpr double {g['name']}[{n}] = {{\n")
            for i in range(0, n, 2):
                chunk = [hx(v) for v in vals[i:i+2]]
                end = "};" if i + 2 >= n else ","
                f.write(f"    {', '.join(chunk)}{end}\n")
            f.write("\n")

        else:
            raise ValueError(f"write_cpp: unknown group kind {kind!r}")


# =============================================================================
# Verification
# =============================================================================

def verify_all(groups):
    max_err = 0.0
    max_err_td = 0.0
    n_checked = 0
    for g in groups:
        if g['kind'] == 'scalar':
            err = verify_dd(g['exact'], g['hi'], g['lo'])
            max_err = max(max_err, err)
            n_checked += 1
        elif g['kind'] == 'array':
            for i in range(len(g['hi'])):
                err = verify_dd(g['exact'][i], g['hi'][i], g['lo'][i])
                max_err = max(max_err, err)
                n_checked += 1
        elif g['kind'] == 'scalar_td':
            err = verify_td(g['exact'], g['hi'], g['mid'], g['lo'])
            max_err_td = max(max_err_td, err)
            n_checked += 1
        elif g['kind'] == 'array_td':
            for i in range(len(g['hi'])):
                err = verify_td(g['exact'][i], g['hi'][i], g['mid'][i],
                                g['lo'][i])
                max_err_td = max(max_err_td, err)
                n_checked += 1
    return max_err, max_err_td, n_checked


# =============================================================================
# Main
# =============================================================================

def main():
    check_only = '--check' in sys.argv

    groups = collect_all()
    max_err, max_err_td, n_checked = verify_all(groups)

    print(f"Verified {n_checked} constants: max DD err {max_err:.3e}, "
          f"max TD err {max_err_td:.3e}", file=sys.stderr)

    tolerance_ok = True
    if max_err > 1e-31:
        print("WARNING: some DD constants exceed 1e-31 relative error",
              file=sys.stderr)
        tolerance_ok = False
    if max_err_td > 1e-47:
        print("WARNING: some TD constants exceed 1e-47 relative error",
              file=sys.stderr)
        tolerance_ok = False

    if check_only:
        buf = io.StringIO()
        write_cpp(groups, buf)
        try:
            with open(CPP_OUT) as f:
                committed = f.read()
        except OSError as e:
            print(f"ERROR: cannot read {CPP_OUT}: {e}", file=sys.stderr)
            sys.exit(1)
        if buf.getvalue() != committed:
            print(f"ERROR: {CPP_OUT} is out of date; "
                  "rerun codegen/gen_constants.py", file=sys.stderr)
            sys.exit(1)
        if not tolerance_ok:
            sys.exit(1)
        print(f"Check-only mode: {CPP_OUT} is up to date.", file=sys.stderr)
        return

    with open(CPP_OUT, 'w') as f:
        write_cpp(groups, f)
    print(f"Wrote {CPP_OUT}", file=sys.stderr)
    if not tolerance_ok:
        sys.exit(1)


if __name__ == '__main__':
    main()
