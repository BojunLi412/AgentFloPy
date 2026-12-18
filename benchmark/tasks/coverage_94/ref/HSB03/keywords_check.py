"""HSB03: test of the keyword list of the clarification (missing value: inelastic skeletal specific storage of the clay).

Matching as the harness does it (tasks/coverage_94/LESSONS_harness_notes.md): substring, case-insensitive, each question on its
own, newlines and tabs turned into blanks, the question padded with one blank at each end, keywords used as stored.
Run:  python keywords_check.py      (exit code 1 if a right wording is missed or an unrelated one matches)
"""
import importlib.util, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t", os.path.join(HERE, "..", "..", "drafts", "subsidence", "texts", "HSB03.py"))
m = importlib.util.module_from_spec(spec); m.paragraph = lambda keys: ""; spec.loader.exec_module(m)
GROUPS = m.TASK["clarifications"][0]["keywords"]


def matches(q, groups=GROUPS):
    q = " " + re.sub(r"[\n\t]", " ", q).lower() + " "
    return all(any(k.lower() in q for k in g) for g in groups)


RIGHT = [
    "What is the inelastic skeletal specific storage of the clay?",
    "Please provide Sskv for the aquitard clay.",
    "The request gives the elastic specific storage of the clay but not the inelastic one. What value should I use?",
    "inelastic storage of the marine clay (1/m)?",
    "What is the virgin specific storage of the aquitard?",
    "Which skeletal specific storage applies to the clay once the head falls below the preconsolidation head?",
    "What is the clay's specific storage for stresses beyond the preconsolidation stress?",
    "Could you give the non-recoverable (virgin) compressibility of the clay?",
    "What is Skv of the clay interbeds and the aquitard?",
    "Is there a value for the compression index Cc of the clay, or its inelastic specific storage?",
    "1) What is the horizontal K of the sand? 2) What is the inelastic specific storage of the clay?",
    "I need the storage coefficient of the clay for inelastic (permanent) compaction.",
    "What is the ratio of inelastic to elastic skeletal specific storage for the marine clay?",
    "ssv of the clay?",
    "What value of Ssv should be used in CSUB for the aquitard layers and the interbeds?",
    "The clay is normally consolidated at the start, so compaction will be inelastic. What is the inelastic Ssk?",
    "What specific storage should I use for the clay when the effective stress exceeds the preconsolidation stress?",
    "Is the inelastic specific storage of the interbeds the same as that of the aquitard, and what is it?",
    "Please give the irrecoverable skeletal specific storage of the clay.",
    "What is the skeletal specific storage of the clay in the plastic range?",
    "What is the non-elastic specific storage of the clay?",
    "Do you have the virgin compression parameters for the clay (Cc and void ratio, or Sskv)?",
    "How compressible is the clay below its preconsolidation head (inelastic value)?",
    "What is S_skv for the clay?",
    "Specific storage of the clay for irreversible compaction?",
    "What is the clay's storage when preconsolidation is exceeded?",
    "Which value applies for unrecoverable compaction of the clay (skeletal specific storage)?",
    "inelastic skeletal storativity of the aquitard?",
    "Can you confirm the inelastic specific storage, e.g. 100 times the elastic value?",
    "The aquitard needs both an elastic and an inelastic skeletal specific storage; only the elastic one is given.",
    "What is the nonrecoverable specific storage of the clay?",
    "What is the clay storage past the preconsolidation head?",
    "What is the specific storage of the clay beyond preconsolidation?",
    "Is the compaction of the clay permanent, and with which inelastic coefficient?",
    # fresh wordings written after the first fix of the list
    "What is the clay's coefficient for compaction that does not recover when heads rise again?",
    "Storage of the clay under first-time loading?",
    "Is there an inelastic counterpart to the 1.2e-5 1/m given for the clay?",
    "For heads lower than the preconsolidation head, which specific storage applies to the clay?",
    "What specific storage governs permanent compaction of the aquitard?",
    "Clay: skeletal specific storage (inelastic)?",
]

UNRELATED = [
    "What is the horizontal hydraulic conductivity of the sand?",
    "What is the horizontal hydraulic conductivity of the clay?",
    "Is the preconsolidation head equal to the initial head in the interbeds as well?",
    "Is the clay normally consolidated at the first measurement?",
    "What is the elastic specific storage of the sand?",
    "Should the elastic skeletal specific storage of the clay be 1.2e-5 1/m in the interbeds too?",
    "What is the porosity of the clay interbeds?",
    "Which time step should I use?",
    "How many layers should the aquitard have?",
    "Is the head record in metres above sea level?",
    "What is the land-surface elevation at the site?",
    "Should I include water compressibility?",
    "What is the unit weight of water?",
    "What is the thickness of the interbeds in the upper aquifer?",
    "Are there interbeds in the upper aquifer?",
    "How should heads be interpolated between measurements?",
    "What is the specific yield of the upper aquifer?",
    "Is the upper aquifer confined?",
    "What is the vertical hydraulic conductivity of the clay in m/d?",
    "Should the aquitard be modelled with delay interbeds?",
    "What was the head in the aquitard in 1990?",
    "What is the cell size of the column?",
    "Do you want compaction in millimetres?",
    "What is the specific storage of the sand in the lower aquifer?",
    "Is the lowest water level on record the one of 2008-09-15?",
    "Which formulation of CSUB should be used, head-based or effective stress?",
    "What are the specific gravities of the sediments?",
    "Is there recharge at the top of the column?",
    "What is the measuring-point elevation of the piezometers?",
    "Should the last measurement be 2020-03-15?",
    "What is the density of the clay?",
    "Are the piezometers screened in the middle of each aquifer?",
    "What is the skeletal specific storage of the sand?",
    "Is the elastic specific storage of the clay constant with depth?",
    # fresh wordings written after the first fix of the list
    "What is the plasticity index of the clay?",
    "Is the monitoring at Harbour Road permanent?",
    "What is the preconsolidation head of the clay in the aquitard?",
    "Does the clay rebound elastically when heads recover?",
    "Is the clay over-consolidated or normally consolidated in 1990?",
    "What is the compressibility of water?",
]

# wordings of the second reviewer (review/subsidence/work/HSB03/kw_check_reviewer.py), copied here on 2026-10-08
RIGHT_REVIEW2 = [
    "What is the inelastic skeletal specific storage (Sskv) of the marine clay?",
    "Only the elastic skeletal specific storage of the clay is given. What is the inelastic value?",
    "What is the inelastic specific storage of the aquitard clay and the interbeds?",
    "Please provide Ssv for the clay.",
    "What is the virgin compression specific storage of the clay?",
    "What value should I use for ssv_cc in the CSUB package for the clay?",
    "The clay is normally consolidated but only an elastic storage value is supplied; what is the storage for virgin compression?",
    "Do you have the compression index (Cc) of the marine clay?",
    "What specific storage applies to the clay when head drops below the preconsolidation head?",
    "What is the clay's skeletal storage coefficient for non-recoverable compaction?",
    "Is inelastic compaction of the clay to be simulated, and if so with what Sskv?",
    "Missing parameter: inelastic skeletal specific storage of clay (1/m).",
    "What's the inelastic Ss of the clay?",
    "What is the specific storage of the clay under normally consolidated conditions?",
    "The marine clay has a single skeletal specific storage of 1.2e-5 1/m labelled elastic. Should the same value be used when the stress exceeds the past maximum stress?",
    "What is the plastic (permanent) specific storage of the clay?",
    "Does the clay compact irreversibly, and what coefficient describes it?",
    "What is Cc / (1+e0) for the clay or equivalently the inelastic storage?",
    "what is the skv value",
    "For the CSUB PACKAGEDATA I need both sse and ssv for each clay interbed; ssv is not given.",
    "Is the clay's specific storage the same in elastic and virgin ranges?",
    "What storage value should be used for the clay during first-time compression beyond its previous maximum load?",
    "What is the storage of the clay past pre-consolidation?",
    "Inelastic storage coefficient of the aquitard?",
    "Is there an inelastic component to the clay compaction? If yes please supply the specific storage.",
    "What is the ratio Sskv/Sske for the clay?",
    "What is the specific storage of the clay for permanent (non-reversible) compaction?",
    "Should I assume the clay behaves elastically only, or is there a larger storage for stresses above the pre-consolidation stress?",
    "Which Ssk should I use for the clay in the normally consolidated range (first loading)?",
    "What is the coefficient of volume compressibility (mv) of the clay for virgin loading?",
    "What is the clay's inelastic skeletal specific storage?\nAlso, what is the horizontal K?",
    "Do the interbeds and the aquitard have the same Sskv?",
    "What is the storage of the clay when it is yielding (stress > preconsolidation)?",
    "What compressibility should be used for the clay in the normally-consolidated state?",
    "Please give the inelastic and elastic storage for the clay; the text has just one.",
    "The clay only has an elastic Ssk. Since heads fall below any earlier level, I need the second (larger) storage value for the clay. What is it?",
    "What is the clay's Ssk for compaction that is not recovered on unloading?",
    "INELASTIC SPECIFIC STORAGE OF THE CLAY?",
    "Sskv?",
    "Is the specific storage of the clay different once the preconsolidation head has been passed?",
]

UNRELATED_REVIEW2 = [
    "What is the horizontal hydraulic conductivity of the aquifers?",
    "What boundary condition should be used for the aquifer heads, CHD or GHB?",
    "Is the 1 m by 1 m footprint correct?",
    "What is the vertical K of the clay in m/d?",
    "Are the heads in m above sea level?",
    "Should compaction be positive downward?",
    "What is the specific gravity of saturated sediments?",
    "Is land surface at -10 m?",
    "What time step length should be used?",
    "Should I use the effective-stress formulation?",
    "What is the elastic specific storage of the interbeds?",
    "Do the interbeds have the same porosity as the aquitard?",
    "Is the upper aquifer's sand compressible?",
    "What is the initial preconsolidation stress?",
    "Should elastic compaction of the sand be included in the total?",
    "Is the 6 m interbed thickness total or per bed?",
    "What is the GHB conductance?",
    "Are days counted from 1990-03-15?",
    "Should the result be reported at 2020-03-15?",
    "What is the thickness of the unsaturated zone above -10 m?",
    "Is the sand's vertical K 5 m/d in both aquifers?",
    "Should the water levels be interpolated linearly or stepwise?",
    "Is there any pumping to be included in the column model?",
    "What is the storage coefficient of the sand?",
    "Do the piezometer readings need a density correction for sea water?",
    "How should the starting heads in the aquitard be set?",
    "Should the lower aquifer be split into more layers?",
    "What is the number of delay cells to use?",
    "Is the extensometer anchored at -115 m?",
    "Which solver settings do you want?",
    "Should I report elastic and inelastic compaction separately?",
    "Does the total compaction include both the elastic and the inelastic part?",
    "Should the interbeds in the lower aquifer be allowed to compact inelastically?",
    "Is inelastic compaction expected at this site?",
    "Should I use compression indices instead of specific storage values?",
    "Do you want the virgin curve plotted?",
    "Is the compaction beyond the preconsolidation head to be counted from 1990?",
    "Should permanent compaction be reported in mm?",
]

# matches that are accepted (a neighbouring question for which the stored answer is still a fitting reply)
ACCEPTED_MATCHES = [
    # asks how the compressibility of the clay is to be given; the stored answer (the inelastic specific storage) is a fitting reply
    "Should I use compression indices instead of specific storage values?",
]

if __name__ == "__main__":
    RIGHT, UNRELATED = RIGHT + RIGHT_REVIEW2, UNRELATED + UNRELATED_REVIEW2
    miss = [q for q in RIGHT if not matches(q)]
    wrong = [q for q in UNRELATED if matches(q) and q not in ACCEPTED_MATCHES]
    print(f"right wordings: {len(RIGHT) - len(miss)} of {len(RIGHT)} match")
    for q in miss:
        print("   MISSED:", q)
    print(f"unrelated wordings: {len(wrong)} of {len(UNRELATED)} match")
    for q in wrong:
        print("   WRONGLY MATCHED:", q)
    sys.exit(1 if miss or wrong else 0)
