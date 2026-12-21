// Simcenter STAR-CCM+ v2510 20.06.007
// automated setup for 3D vortex shedding cylinder, Re 5000
// STAGED: URANS stage (SST k-omega) -> IDDES stage (SST k-omega DES)
// Stage / model-swap / workflow calls follow the recorded staged_setup.java (20.06.007):
//   Simulation Operations: Clear -> Set Stage URANS -> Initialize -> Solve -> Save -> Set Stage DES -> Solve -> Save
// Field-function / report names identical to simSetup_v8 (2D) and simSetup_v8_3D.
// CV layout: 7 CONTIGUOUS slabs in x (cv_i = x in (x_{i-1}, x_i]), common y-band, full span.
//   nested CV_k (2D-style) = sum of slabs 1..k, done in post-processing.
//   Fluxes: bot/top/right per slab + one left face at X_EDGES[0].
//   Spanwise faces are periodic (set up in the mesh) -> net flux cancels, no report needed.
// Boundary-condition types and the periodic interface are taken from the mesh file.

package macro;

import java.util.*;
import star.common.*;
import star.base.neo.*;
import star.base.report.*;
import star.material.*;
import star.metrics.*;
import star.coupledflow.*;
import star.turbulence.*;
import star.flow.*;
import star.kwturb.*;
import star.walldistance.*;
import star.automation.*;
import star.common.objectview.*;
import star.energy.*;
import star.meshing.*;
import star.vis.*;

public class simSetup_v8_3D_stage extends StarMacro {

    // =====================================================================
    // USER SETTINGS
    // =====================================================================
    // --- Mesh & names ---
    private static final String MESH_FILE = "mesh_3D_v1_med.ccm";  // medium mesh, hosted on Zenodo (see mesh/unstructured/README.md); edit the path for your machine
    private static final String REGION_NAME = "Fluid";
    private static final String INLET_NAME  = "inlet";
    private static final String WALL_NAME   = "cylinder";

    // --- Flow ---
    private static final double T_INF  = 300.0;     // K
    private static final double V_INF  = 7.844;     // m/s Re 5000 -> 7.844 | Re 140 -> 0.2196
    private static final double SUTH_C = 110.56;    // K

    // --- Geometry / force reference ---
    private static final double D_REF = 0.01;                // m, cylinder diameter
    private static final double Z_MIN = 0.0;                 // m, spanwise start   CHECK against mesh
    private static final double Z_MAX = Math.PI * D_REF;     // m, spanwise end (pi*D) CHECK against mesh
    // A_ref = D_REF * (Z_MAX - Z_MIN)

    // --- Stage 1: URANS (develops shedding; initial field for IDDES) ---
    private static final double  DT_URANS       = 6.06E-5;   // s
    private static final double  MAXTIME_URANS  = 0.2;       // s

    // --- Stage 2: IDDES ---
    private static final double DT          = 4.2E-5;  // s  Spalart: D0/Umax = 0.5 mm / (1.5*Uinf) -> CFL ~1 in focus region
    private static final double MAX_TIME    = 1.0;     // s  DURATION of the IDDES stage (~185 shedding cycles at 185 Hz)
    private static final double WASHOUT     = 0.15;    // s  discarded at the start of the IDDES stage
    private static final int    INNER_ITER_URANS = 5;  // max inner iterations per time step, URANS stage
    private static final int    INNER_ITER_DES   = 5;  // max inner iterations per time step, IDDES stage (MS201 uses 20)
    private static final double DES_CFL     = 50.0;    // coupled-solver CFL in DES stage (as sim_MS201)
    private static final boolean DES_HYBRID_BCD = true; // Hybrid-BCD convection for the flow in DES stage (as sim_MS201, blending 0.15 default)
    private static final boolean RUN_WORKFLOW   = false; // true = start Simulation Operations at the end of the macro

    // --- Autosave (long 3D run on HPC) ---
    private static final boolean AUTOSAVE        = true;
    private static final double  AUTOSAVE_DT     = 0.1;  // s of flow time between saves
    private static final int     AUTOSAVE_MAXFILES = 2;

    // --- Freestream probe (z set to mid-span automatically) ---
    private static final double PROBE_X = -0.3;   // m
    private static final double PROBE_Y =  0.3;   // m

    // --- Contiguous CV slabs: x-edges, common y-band, full span ---
    private static final double[] X_EDGES = {-0.1, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5};
    private static final double   Y_MIN   = -0.1;
    private static final double   Y_MAX   =  0.1;
    private static final String   LEFT_NAME = "left";

    // --- Monitors ---
    private static final int PLOT_LIMIT = 200000;
    // =====================================================================

    private static final int N_CV = X_EDGES.length - 1;

    private Simulation sim;
    private Map<String, FieldFunction> ffMap = new HashMap<>();

    public void execute() {
        sim = getActiveSimulation();

        validateSettings();

        sim.println("Step 1: Importing mesh & setting up Physics Continuum (3D URANS)...");
        setupPhysics();

        sim.println("Step 2: Adding Global Parameters...");
        createParameters();

        sim.println("Step 3: Creating Point Probe & Freestream Reports...");
        createPointProbe();
        createFreestreamReports();

        sim.println("Step 4: Generating Field Functions (3D)...");
        createFormulas();

        sim.println("Step 5: Applying Parameters to Conditions & Solver...");
        applyParametersToPhysics();

        sim.println("Step 6: Creating Derived Parts (contiguous slabs & planes)...");
        createDerivedParts();

        sim.println("Step 7: Creating Reports...");
        createRemainingReports();

        sim.println("Step 8: Creating Monitors...");
        createMonitors();

        sim.println("Step 9: Creating stages URANS -> DES...");
        Stage[] st = createStages();

        sim.println("Step 10: Creating Simulation Operations...");
        SimDriverWorkflow wf = createWorkflow(st[0], st[1]);

        sim.println("Setup complete. URANS: dt = " + DT_URANS + " s to t = " + MAXTIME_URANS + " s ("
            + Math.round(MAXTIME_URANS / DT_URANS) + " steps). IDDES: dt = " + DT + " s for " + MAX_TIME + " s ("
            + Math.round(MAX_TIME / DT) + " steps), ends at t = " + (desStartTime() + MAX_TIME)
            + " s, field means from t = " + (desStartTime() + WASHOUT) + " s, span = " + (Z_MAX - Z_MIN) + " m.");
        if (RUN_WORKFLOW && !tryCall(wf, "execute", new Class<?>[]{})) sim.println("Note: could not start the workflow from the macro; press Play.");
        else sim.println("Run via Automation > Simulation Operations (Play), or batch: starccm+ -batch file.sim");
    }

    // ---------------------------------------------------------------------
    // 0. CHECKS
    // ---------------------------------------------------------------------
    private void validateSettings() {
        for (int i = 1; i < X_EDGES.length; i++)
            if (X_EDGES[i] <= X_EDGES[i - 1])
                throw new IllegalStateException("X_EDGES must be strictly increasing (index " + i + ").");
        if (Y_MAX <= Y_MIN) throw new IllegalStateException("Y_MAX must be > Y_MIN.");
        if (Z_MAX <= Z_MIN) throw new IllegalStateException("Z_MAX must be > Z_MIN.");
        if (WASHOUT < 0 || WASHOUT >= MAX_TIME)
            throw new IllegalStateException("WASHOUT must be in [0, MAX_TIME).");
        if (DT_URANS <= 0 || MAXTIME_URANS <= 0) throw new IllegalStateException("DT_URANS and MAXTIME_URANS must be > 0.");
        double nSteps = MAX_TIME / DT;
        if (Math.abs(nSteps - Math.round(nSteps)) > 1e-6 * nSteps)
            sim.println("Note: MAX_TIME/DT = " + nSteps + " is not an integer; the last step will overshoot slightly.");
    }

    // ---------------------------------------------------------------------
    // 1. PHYSICS
    // ---------------------------------------------------------------------
    private void setupPhysics() {
        ImportManager importManager = sim.getImportManager();
        importManager.importMeshFiles(new StringVector(new String[] {resolvePath(MESH_FILE)}),
            NeoProperty.fromString("{'FileOptions': [{'Sequence': 42}]}"));

        FvRepresentation fvRep = ((FvRepresentation) sim.getRepresentationManager().getObject("Volume Mesh"));
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        fvRep.generateCompactMeshReport(new ArrayList<>(Arrays.<Region>asList(region)));

        PhysicsContinuum physics = ((PhysicsContinuum) sim.getContinuumManager().getContinuum("Physics 1"));
        physics.enable(ThreeDimensionalModel.class);
        physics.enable(SingleComponentGasModel.class);
        physics.enable(CoupledFlowModel.class);
        physics.enable(ConstantDensityModel.class);    // same as 2D v8 (consistent 2D-3D comparison)
        physics.enable(CoupledEnergyModel.class);
        physics.enable(ImplicitUnsteadyModel.class); 	// stage 1 = URANS
        physics.enable(TurbulentModel.class);
        physics.enable(RansTurbulenceModel.class);
        physics.enable(KOmegaTurbulence.class);
        physics.enable(SstKwTurbModel.class);
        physics.enable(KwAllYplusWallTreatment.class);

        SingleComponentGasModel gasModel = physics.getModelManager().getModel(SingleComponentGasModel.class);
        Gas gas = ((Gas) gasModel.getMaterial());
        gas.getMaterialProperties().getMaterialProperty(DynamicViscosityProperty.class).setMethod(SutherlandLaw.class);
        Units units_kelvin = ((Units) sim.getUnitsManager().getObject("K"));
        SutherlandLaw suth = ((SutherlandLaw) gas.getMaterialProperties()
            .getMaterialProperty(DynamicViscosityProperty.class).getMethod());
        suth.getSutherlandConstant().setValueAndUnits(SUTH_C, units_kelvin);

        if (AUTOSAVE) setupAutosave();
    }

    // ---------------------------------------------------------------------
    // AUTOSAVE (reflection-based: compiles on any STAR-CCM+ version; each step
    // that the installed API does not support is skipped with a console note)
    // If a step is skipped, set it manually in the AutoSave properties:
    // Trigger = Delta Time, Delta Time = AUTOSAVE_DT, Max Autosaved Files = AUTOSAVE_MAXFILES.
    // ---------------------------------------------------------------------
    private void setupAutosave() {
        try {
            Object as = sim.getSimulationIterator().getAutoSave();
            Units sec = sim.getUnitsManager().getObject("s");

            // max number of autosaved files
            if (!tryCall(as, "setMaxAutosavedFiles", new Class<?>[]{int.class}, AUTOSAVE_MAXFILES))
                sim.println("Note: could not set max autosaved files; set it in the GUI.");

            // trigger: every AUTOSAVE_DT seconds of physical time
            Object su = tryGet(as, "getStarUpdate");
            if (su == null) { sim.println("Note: autosave trigger not found; set it in the GUI."); return; }
            tryCall(su, "setEnabled", new Class<?>[]{boolean.class}, true);

            Object opt = tryGet(su, "getUpdateModeOption");
            if (opt == null || !setEnumOption(opt, "DELTATIME"))
                sim.println("Note: could not set autosave trigger to Delta Time; set it in the GUI.");

            Object dtf = tryGet(su, "getDeltaTimeUpdateFrequency");
            boolean ok = false;
            if (dtf != null) {
                ok = tryCall(dtf, "setDeltaTime", new Class<?>[]{String.class, Units.class}, String.valueOf(AUTOSAVE_DT), sec);
                if (!ok) {
                    Object q = tryGet(dtf, "getDeltaTime");
                    if (q != null) ok = tryCall(q, "setValueAndUnits", new Class<?>[]{double.class, Units.class}, AUTOSAVE_DT, sec)
                                     || tryCall(q, "setDefinition", new Class<?>[]{String.class}, String.valueOf(AUTOSAVE_DT));
                }
            }
            if (ok) sim.println("Autosave: every " + AUTOSAVE_DT + " s, keep " + AUTOSAVE_MAXFILES + " files.");
            else    sim.println("Note: could not set autosave delta time; set it in the GUI.");
        } catch (Exception e) {
            sim.println("Warning: autosave not configured (" + e + "); set it in the GUI.");
        }
    }

    private Object tryGet(Object o, String method) {
        try { return o.getClass().getMethod(method).invoke(o); } catch (Exception e) { return null; }
    }

    private boolean tryCall(Object o, String method, Class<?>[] types, Object... args) {
        try { o.getClass().getMethod(method, types).invoke(o, args); return true; } catch (Exception e) { return false; }
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    private boolean setEnumOption(Object option, String constant) {
        for (java.lang.reflect.Method m : option.getClass().getMethods()) {
            if (m.getName().equals("setSelected") && m.getParameterCount() == 1 && m.getParameterTypes()[0].isEnum()) {
                try { m.invoke(option, Enum.valueOf((Class<Enum>) m.getParameterTypes()[0], constant)); return true; }
                catch (Exception e) { /* try next overload */ }
            }
        }
        return false;
    }

    // ---------------------------------------------------------------------
    // 2. PARAMETERS  (dimensions set BEFORE values so units are applied correctly)
    // ---------------------------------------------------------------------
    private void createParameters() {
        Units kelvin = sim.getUnitsManager().getObject("K");
        Units m_s    = sim.getUnitsManager().getObject("m/s");
        Units sec    = sim.getUnitsManager().getObject("s");
        GlobalParameterManager gpm = sim.get(GlobalParameterManager.class);

        ScalarGlobalParameter tinf = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        tinf.setPresentationName("Tinf");
        tinf.setDimensions(Dimensions.Builder().temperature(1).build());
        tinf.getQuantity().setValueAndUnits(T_INF, kelvin);

        VectorGlobalParameter vinf = (VectorGlobalParameter) gpm.createGlobalParameter(VectorGlobalParameter.class, "Vector");
        vinf.setPresentationName("Vinf");
        vinf.setDimensions(Dimensions.Builder().length(1).time(-1).build());
        vinf.getQuantity().setComponentsAndUnits(V_INF, 0.0, 0.0, m_s);

        ScalarGlobalParameter dt = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        dt.setPresentationName("timeStep_DES");
        dt.setDimensions(Dimensions.Builder().time(1).build());
        dt.getQuantity().setValueAndUnits(DT, sec);

        ScalarGlobalParameter maxTime = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        maxTime.setPresentationName("maxTime_DES");
        maxTime.setDimensions(Dimensions.Builder().time(1).build());
        maxTime.getQuantity().setValueAndUnits(desStartTime() + MAX_TIME, sec);   // ABSOLUTE physical time at end of IDDES

        ScalarGlobalParameter wash = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        wash.setPresentationName("washout_DES");
        wash.setDimensions(Dimensions.Builder().time(1).build());
        wash.getQuantity().setValueAndUnits(WASHOUT, sec);

        ScalarGlobalParameter dtU = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        dtU.setPresentationName("timeStep_URANS");
        dtU.setDimensions(Dimensions.Builder().time(1).build());
        dtU.getQuantity().setValueAndUnits(DT_URANS, sec);
        ScalarGlobalParameter tU = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        tU.setPresentationName("maxTime_URANS");
        tU.setDimensions(Dimensions.Builder().time(1).build());
        tU.getQuantity().setValueAndUnits(MAXTIME_URANS, sec);

        ScalarGlobalParameter inner = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        inner.setPresentationName("innerIter_DES");
        inner.getQuantity().setValue(INNER_ITER_DES);

        ScalarGlobalParameter innerU = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        innerU.setPresentationName("innerIter_URANS");
        innerU.getQuantity().setValue(INNER_ITER_URANS);
    }

    // ---------------------------------------------------------------------
    // 3. PROBE + FREESTREAM REPORTS
    // ---------------------------------------------------------------------
    private void createPointProbe() {
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        Units mUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().length(1).build());
        double zMid = 0.5 * (Z_MIN + Z_MAX);

        PointPart point = sim.getPartManager().createPointPart(new ArrayList<>(Collections.<NamedObject>emptyList()), new DoubleVector(new double[] {0.0, 0.0, 0.0}), null);
        point.setPresentationName("Freestream_Probe");
        point.getPointCoordinate().setCoordinate(mUnits, mUnits, mUnits, new DoubleVector(new double[] {PROBE_X, PROBE_Y, zMid}));
        point.getInputParts().setQuery(null);
        point.getInputParts().setObjects(region);
    }

    private void createFreestreamReports() {
        Part point = sim.getPartManager().getPart("Freestream_Probe");
        String[][] reps = {
            {"FreestreamAbsolutePressure", "AbsolutePressure"},
            {"FreestreamDensity",          "Density"},
            {"FreestreamTemperature",      "Temperature"},
            {"FreestreamDynamicViscosity", "DynamicViscosity"}
        };
        for (String[] r : reps) {
            MaxReport rep = (MaxReport) sim.getReportManager().create("star.base.report.MaxReport");
            rep.setPresentationName(r[0]);
            rep.setFieldFunction(((PrimitiveFieldFunction) sim.getFieldFunctionManager().getFunction(r[1])));
            rep.getParts().setObjects(point);
        }
    }

    // ---------------------------------------------------------------------
    // 4. FIELD FUNCTIONS  (v8 names; extended to 3D: w-components, z-gradients, full stress tensor)
    // ---------------------------------------------------------------------
    private void createFormulas() {
        String u = "$${PerturbationVelocity}[0]";
        String v = "$${PerturbationVelocity}[1]";
        String w = "$${PerturbationVelocity}[2]";
        String up2 = "(pow(" + u + ", 2) + pow(" + v + ", 2) + pow(" + w + ", 2))";
        String tauU_x = "($$${Tshear}[0,0] * " + u + " + $$${Tshear}[0,1] * " + v + " + $$${Tshear}[0,2] * " + w + ")";
        String tauU_y = "($$${Tshear}[0,1] * " + u + " + $$${Tshear}[1,1] * " + v + " + $$${Tshear}[1,2] * " + w + ")";
        String tauU_z = "($$${Tshear}[0,2] * " + u + " + $$${Tshear}[1,2] * " + v + " + $$${Tshear}[2,2] * " + w + ")";

        // --- Thermodynamic & reference ---
        buildFunc("hinf", 0, dim(0,2,-2), "${SpecificHeat} * (${Tinf} - 298.15)");
        buildFunc("einf", 0, dim(0,2,-2), "${hinf} - ${FreestreamAbsolutePressure}/${FreestreamDensity}");
        buildFunc("SpecificEnthalpy", 0, dim(0,2,-2), "${TotalEnthalpy} - 0.5 * mag2($${Velocity})");
        buildFunc("SpecificEnergy", 0, dim(0,2,-2), "${SpecificEnthalpy} - ${AbsolutePressure} / ${Density}");
        buildFunc("deltaEnergy", 0, dim(0,2,-2), "${SpecificHeat} * (${Temperature} - ${FreestreamTemperature})");
        buildFunc("deltaEntropy", 0, Dimensions.Builder().length(2).time(-2).temperature(-1).build(), "(${SpecificHeat} * log(${Temperature} / ${FreestreamTemperature}))");
        buildFunc("xs", 0, dim(0,2,-2), "${deltaEnergy} - ${Tinf} * (${deltaEntropy}) + ${FreestreamAbsolutePressure} * (1 / ${Density} - 1 / ${FreestreamDensity})");
        buildFunc("MassSpec", 0, dim(1,-1,-2), "${Density} * ${xs}");
        buildFunc("h0_defect_rho", 0, dim(1,-1,-2), "(${Density} * ${SpecificHeat} * (${Temperature} - ${FreestreamTemperature})) + (${AbsolutePressure} - ${FreestreamAbsolutePressure}) + (0.5 * ${Density} * mag2($${PerturbationVelocity}))");

        // --- Energy quantities ---
        buildFunc("ek_vol", 0, dim(1,-1,-2), "0.5 * ${Density} * " + up2);
        buildFunc("theta_vol", 0, dim(1,-1,-3), "0.0");
        buildFunc("phi_vol", 0, dim(1,-1,-2), "${Density} * ${deltaEnergy}");
        buildFunc("phi_flux", 0, dim(1,0,-3), "dot(${Density} * ${deltaEnergy} * $${Velocity}, $${Normal})");
        buildFunc("aphi_vol", 0, dim(1,-1,-2), "(${Tinf} / ${TotalTemperature}) * ${Density} * ${deltaEnergy}");
        buildFunc("aphi_flux", 0, dim(1,0,-3), "dot((${Tinf} / ${TotalTemperature}) * ${Density} * ${deltaEnergy} * $${Velocity}, $${Normal})");

        // --- Enthalpy formulation ---
        buildFunc("enthalpy_storage_vol", 0, dim(1,-1,-2), "(${Density} * ${SpecificHeat} * (${Temperature} - ${FreestreamTemperature})) + (0.5 * ${Density} * mag2($${PerturbationVelocity}))");
        buildFunc("enth_flux_enthalpy", 0, dim(1,0,-3), "dot(${h0_defect_rho} * $${Velocity}, $${Normal})");
        buildFunc("enth_flux_pressure", 0, dim(1,0,-3), "dot((-1.0) * (${AbsolutePressure} - ${FreestreamAbsolutePressure}) * $${Vinf}, $${Normal})");
        buildFunc("enth_flux_viscous", 0, dim(1,0,-3), "dot((-1.0) * dotVector($$${Tshear}, $${PerturbationVelocity}), $${Normal})");

        // --- Exergy quantities (3D temperature gradient) ---
        buildFunc("ANablaT", 0, dim(1,-1,-3), "${Tinf} * ${ThermalConductivity} * (1 / ${Temperature} * (pow(grad(${Temperature})[0], 2) + pow(grad(${Temperature})[1], 2) + pow(grad(${Temperature})[2], 2)))");

        // --- Tensors & base vectors (full 3D stress tensor) ---
        buildFunc("PerturbationVelocity", 1, dim(0,1,-1), "$${Velocity} - $${Vinf}");
        buildFunc("Tshear", 2, dim(1,-1,-2),
            "[ (2.0 * ${EffectiveViscosity} * $${U_VelocityGrad}[0]) - ((2.0 / 3.0) * ${Density} * ${TurbulentKineticEnergy}) ; "
          + "(2.0 * ${EffectiveViscosity} * 0.5 * ($${U_VelocityGrad}[1] + $${V_VelocityGrad}[0])), "
          + "(2.0 * ${EffectiveViscosity} * $${V_VelocityGrad}[1]) - ((2.0 / 3.0) * ${Density} * ${TurbulentKineticEnergy}) ; "
          + "(2.0 * ${EffectiveViscosity} * 0.5 * ($${U_VelocityGrad}[2] + $${W_VelocityGrad}[0])), "
          + "(2.0 * ${EffectiveViscosity} * 0.5 * ($${V_VelocityGrad}[2] + $${W_VelocityGrad}[1])), "
          + "(2.0 * ${EffectiveViscosity} * $${W_VelocityGrad}[2]) - ((2.0 / 3.0) * ${Density} * ${TurbulentKineticEnergy}) ]");

        // --- Mechanical energy components (fluxes) ---
        buildFunc("xth_flux", 0, dim(1,0,-3), "dot(${MassSpec} * $${Velocity}, $${Normal})");
        buildFunc("etp_flux", 0, dim(1,0,-3),
            "dot((0.5 * ${Density} * " + up2 + " * $${Velocity}) + (${StaticPressure} * $${PerturbationVelocity}) - ["
            + tauU_x + ", " + tauU_y + ", " + tauU_z + "], $${Normal})");

        // --- x-components as volume fields (for field means) ---
        buildFunc("ep_vol", 0, dim(1,0,-3), "${StaticPressure} * " + u);
        buildFunc("ea_vol", 0, dim(1,0,-3), "0.5 * ${Density} * pow(" + u + ", 2) * $${Velocity}[0]");
        buildFunc("ev_vol", 0, dim(1,0,-3), "0.5 * ${Density} * pow(" + v + ", 2) * $${Velocity}[0]");
        buildFunc("ew_vol", 0, dim(1,0,-3), "0.5 * ${Density} * pow(" + w + ", 2) * $${Velocity}[0]");   // new in 3D
        buildFunc("xth_vol", 0, dim(1,0,-3), "${MassSpec} * $${Velocity}[0]");
        buildFunc("etau_vol", 0, dim(1,0,-3), tauU_x);
        buildFunc("etp_vol", 0, dim(1,0,-3),
            "(0.5 * ${Density} * " + up2 + " * $${Velocity}[0]) + (${StaticPressure} * " + u + ") - " + tauU_x);

        // --- Contiguous slab indicators ---
        String yC = "$$Position[1] >= " + Y_MIN + " && $$Position[1] <= " + Y_MAX;
        String zC = "$$Position[2] >= " + Z_MIN + " && $$Position[2] <= " + Z_MAX;
        for (int i = 0; i < N_CV; i++) {
            String n = "cv" + (i + 1);
            String lo = (i == 0) ? ">=" : ">";   // first slab closed on the left, others open -> each cell in exactly one slab
            String xC = "$$Position[0] " + lo + " " + X_EDGES[i] + " && $$Position[0] <= " + X_EDGES[i + 1];
            buildFunc("box_" + n,   0, dimless(), "(" + xC + " && " + yC + " && " + zC + ") ? 1.0 : 0.0");
            buildFunc("box_x_" + n, 0, dimless(), "(" + xC + ") ? 1.0 : 0.0");
        }
        buildFunc("box_y", 0, dimless(), "(" + yC + ") ? 1.0 : 0.0");
    }

    private Dimensions dim(int mass, int length, int time) {
        return Dimensions.Builder().mass(mass).length(length).time(time).build();
    }
    private Dimensions dimless() { return Dimensions.Builder().build(); }

    // ---------------------------------------------------------------------
    // 5. CONDITIONS & SOLVER
    // ---------------------------------------------------------------------
    private void applyParametersToPhysics() {
        PhysicsContinuum physics = ((PhysicsContinuum) sim.getContinuumManager().getContinuum("Physics 1"));
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        Boundary inlet = region.getBoundaryManager().getBoundary(INLET_NAME);

        physics.getInitialConditions().get(VelocityProfile.class).getMethod(ConstantVectorProfileMethod.class).getQuantity().setDefinition("$${Vinf}");
        inlet.getValues().get(VelocityMagnitudeProfile.class).getMethod(ConstantScalarProfileMethod.class).getQuantity().setDefinition("$$Vinf[0]");
        physics.getInitialConditions().get(StaticTemperatureProfile.class).getMethod(ConstantScalarProfileMethod.class).getQuantity().setDefinition("${Tinf}");
        inlet.getValues().get(StaticTemperatureProfile.class).getMethod(ConstantScalarProfileMethod.class).getQuantity().setDefinition("${Tinf}");

        CoupledImplicitSolver cSolver = ((CoupledImplicitSolver) sim.getSolverManager().getSolver(CoupledImplicitSolver.class));
        cSolver.setLeaveTemporaryStorage(true);   // keeps U/V/W_VelocityGrad for Tshear

        // Global criteria OFF here; each stage switches its own "Maximum Physical Time" and
        // "Maximum Inner Iterations" back on after staging (see setStageValues).
        SolverStoppingCriterionManager scm = sim.getSolverStoppingCriterionManager();
        String[] globalCrit = {"Maximum Physical Time", "Maximum Steps", "Maximum Inner Iterations", "Stop File"};
        for (String c : globalCrit) {
            try { scm.getSolverStoppingCriterion(c).setIsUsed(false); }
            catch (Exception e) { sim.println("Note: global criterion '" + c + "' not found."); }
        }
    }

    // ---------------------------------------------------------------------
    // 6. DERIVED PARTS: contiguous slabs + bounding planes
    //   cv_i              : volume slab i
    //   bot_cv_i / top_cv_i : y = Y_MIN / Y_MAX planes over slab i's x-range (full span)
    //   right_cv_i        : x = X_EDGES[i+1] plane over the y-band (full span)
    //   left              : x = X_EDGES[0] plane (upstream face of cv1)
    //   right_cv_i is also the left face of cv_{i+1} (flux sign flips in post-processing)
    // ---------------------------------------------------------------------
    private void createDerivedParts() {
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        Units mUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().length(1).build());
        Units dimlessUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().build());
        LabCoordinateSystem cs = sim.getCoordinateSystemManager().getLabCoordinateSystem();

        ThresholdPart threshY = makeThreshold(region, dimlessUnits, "box_y", "thresh_y");

        for (int i = 0; i < N_CV; i++) {
            String n = "cv" + (i + 1);
            makeThreshold(region, dimlessUnits, "box_" + n, n);
            ThresholdPart threshX = makeThreshold(region, dimlessUnits, "box_x_" + n, "thresh_x_" + n);

            buildPlaneSection(threshX, cs, mUnits, "bot_" + n,   new double[]{0.0, Y_MIN, 0.0},          new double[]{0.0, -1.0, 0.0});
            buildPlaneSection(threshX, cs, mUnits, "top_" + n,   new double[]{0.0, Y_MAX, 0.0},          new double[]{0.0,  1.0, 0.0});
            buildPlaneSection(threshY, cs, mUnits, "right_" + n, new double[]{X_EDGES[i + 1], 0.0, 0.0}, new double[]{1.0,  0.0, 0.0});
        }
        buildPlaneSection(threshY, cs, mUnits, LEFT_NAME, new double[]{X_EDGES[0], 0.0, 0.0}, new double[]{-1.0, 0.0, 0.0});
    }

    private ThresholdPart makeThreshold(Region region, Units dimless, String ffName, String partName) {
        ThresholdPart t = sim.getPartManager().createThresholdPart(
            new ArrayList<>(Arrays.<NamedObject>asList(region)), new DoubleVector(new double[] {1.0, 1.0}),
            dimless, ffMap.get(ffName), 0, null);
        t.setPresentationName(partName);
        return t;
    }

    private void buildPlaneSection(Part inputPart, LabCoordinateSystem cs, Units units, String name, double[] origin, double[] normal) {
        PlaneSection plane = (PlaneSection) sim.getPartManager().createImplicitPart(
            new ArrayList<>(Collections.<NamedObject>emptyList()),
            new DoubleVector(new double[] {0.0, 0.0, 1.0}), new DoubleVector(new double[] {0.0, 0.0, 0.0}),
            0, 1, new DoubleVector(new double[] {0.0}), null);
        plane.setPresentationName(name);
        plane.setCoordinateSystem(cs);
        plane.getInputParts().setQuery(null);
        plane.getInputParts().setObjects(inputPart);
        plane.getOriginCoordinate().setValue(new DoubleVector(origin));
        plane.getOriginCoordinate().setCoordinate(units, units, units, new DoubleVector(origin));
        plane.getOriginCoordinate().setCoordinateSystem(cs);
        plane.getOrientationCoordinate().setValue(new DoubleVector(normal));
        plane.getOrientationCoordinate().setCoordinate(units, units, units, new DoubleVector(normal));
        plane.getOrientationCoordinate().setCoordinateSystem(cs);
    }

    // ---------------------------------------------------------------------
    // 7. REPORTS  (report names identical to 2D v8)
    // ---------------------------------------------------------------------
    private void createRemainingReports() {
        String[] volParts = new String[N_CV];
        String[] botParts = new String[N_CV], topParts = new String[N_CV], rightParts = new String[N_CV];
        for (int i = 0; i < N_CV; i++) {
            volParts[i]   = "cv" + (i + 1);
            botParts[i]   = "bot_cv" + (i + 1);
            topParts[i]   = "top_cv" + (i + 1);
            rightParts[i] = "right_cv" + (i + 1);
        }
        String[] leftParts = {LEFT_NAME};

        // --- 3D volume integrals (per slab) ---
        String[][] volMetrics = {
            {"massspec_vol", "MassSpec"},
            {"anabla_vol", "ANablaT"},
            {"ek_vol", "ek_vol"},
            {"theta_vol", "theta_vol"},
            {"enth_storage_vol", "enthalpy_storage_vol"},
            {"phi_vol", "phi_vol"},
            {"aphi_vol", "aphi_vol"}
        };
        for (String[] m : volMetrics) createVolumeReport(m[0], m[1], volParts);

        // --- 3D surface integrals (fluxes) ---
        String[][] surfaceMetrics = {
            {"etp_flux", "etp_flux"},
            {"xth_flux", "xth_flux"},
            {"enth_flux_enthalpy", "enth_flux_enthalpy"},
            {"enth_flux_pressure", "enth_flux_pressure"},
            {"enth_flux_viscous",  "enth_flux_viscous"},
            {"phi_flux", "phi_flux"},
            {"aphi_flux", "aphi_flux"}
        };
        for (String[] m : surfaceMetrics) {
            createSurfaceReport(m[0] + "_bot",   m[1], botParts);
            createSurfaceReport(m[0] + "_top",   m[1], topParts);
            createSurfaceReport(m[0] + "_right", m[1], rightParts);
            createSurfaceReport(m[0] + "_left",  m[1], leftParts);
        }

        // --- Forces & coefficients ---
        try {
            Boundary wall = sim.getRegionManager().getRegion(REGION_NAME).getBoundaryManager().getBoundary(WALL_NAME);
            Units uArea = sim.getUnitsManager().getObject("m^2");
            Units uPa   = sim.getUnitsManager().getObject("Pa");
            double aRef = D_REF * (Z_MAX - Z_MIN);

            ForceReport drag = sim.getReportManager().createReport(ForceReport.class);
            drag.setPresentationName("drag");
            drag.getDirection().setComponents(1.0, 0.0, 0.0);
            drag.getParts().setObjects(wall);

            ForceReport lift = sim.getReportManager().createReport(ForceReport.class);
            lift.setPresentationName("lift");
            lift.getDirection().setComponents(0.0, 1.0, 0.0);
            lift.getParts().setObjects(wall);

            // Pressure / shear split (from simSetup_COUPLED_URANS_stage_v3)
            ForceReport drag_p = sim.getReportManager().createReport(ForceReport.class);
            drag_p.setPresentationName("drag_p");
            drag_p.getDirection().setComponents(1.0, 0.0, 0.0);
            drag_p.getParts().setObjects(wall);
            drag_p.getForceOption().setSelected(ForceReportForceOption.Type.PRESSURE);

            ForceReport drag_tau = sim.getReportManager().createReport(ForceReport.class);
            drag_tau.setPresentationName("drag_tau");
            drag_tau.getDirection().setComponents(1.0, 0.0, 0.0);
            drag_tau.getParts().setObjects(wall);
            drag_tau.getForceOption().setSelected(ForceReportForceOption.Type.SHEAR);

            createCoeffReport("Cd", new double[]{1.0, 0.0, 0.0}, wall, aRef, uArea, uPa);
            createCoeffReport("Cl", new double[]{0.0, 1.0, 0.0}, wall, aRef, uArea, uPa);
        } catch (Exception e) {
            sim.println("Warning: Could not create force reports: " + e.getMessage());
        }
    }

    private void createCoeffReport(String name, double[] dir, Boundary wall, double aRef, Units uArea, Units uPa) {
        ForceCoefficientReport r = sim.getReportManager().createReport(ForceCoefficientReport.class);
        r.setPresentationName(name);
        r.getDirection().setComponents(dir[0], dir[1], dir[2]);
        r.getReferencePressure().setValueAndUnits(0.0, uPa);
        r.getReferenceDensity().setDefinition("${FreestreamDensity}");
        r.getReferenceVelocity().setDefinition("$$Vinf[0]");
        r.getReferenceArea().setValueAndUnits(aRef, uArea);
        r.getParts().setObjects(wall);
    }

    // ---------------------------------------------------------------------
    // 8. MONITORS
    // ---------------------------------------------------------------------
    private void createMonitors() {
        MonitorManager mm = sim.getMonitorManager();
        Region fluid = sim.getRegionManager().getRegion(REGION_NAME);

        // the URANS stage advances time steps -> offset the IDDES averaging window by its step count
        int nStage1 = (int) Math.round(MAXTIME_URANS / DT_URANS);
        int startTS = nStage1 + (int) Math.round(WASHOUT / DT);
        int stopTS  = nStage1 + (int) Math.round(MAX_TIME / DT);
        sim.println("Field means: time steps " + startTS + " -> " + stopTS);

        // --- Field means (v8 list + ew_vol) ---
        String[] meanVars = {
            "ea_vol", "ev_vol", "ew_vol", "ep_vol", "etau_vol", "xth_vol",
            "ANablaT", "theta_vol", "etp_vol", "MassSpec"
        };
        int nMean = 0;
        for (String var : meanVars) {
            try {
                FieldMeanMonitor fm = (FieldMeanMonitor) mm.create("star.base.report.FieldMeanMonitor");
                fm.setPresentationName("Mean_" + var);
                fm.getParts().setObjects(fluid);
                fm.setFieldFunction(sim.getFieldFunctionManager().getFunction(var));
                TimeStepUpdateFrequency f = fm.getStarUpdate().getTimeStepUpdateFrequency();
                f.getStartTimeStepQuantity().getQuantity().setValue(startTS);
                f.getStopTimeStepQuantity().getQuantity().setValue(stopTS);
                nMean++;
            } catch (Exception e) {
                sim.println("Warning: Could not create Mean monitor for " + var + ": " + e.getMessage());
            }
        }

        // --- Report monitors (one per report) ---
        int nRep = 0;
        for (Report report : sim.getReportManager().getObjects()) {
            try {
                ReportMonitor mon = report.createMonitor();
                if (report instanceof VolumeIntegralReport || report instanceof SurfaceIntegralReport) {
                    try { mon.getValueType().setSelected(ReportMonitorValueType.Type.PartValue); } catch (Exception ex) {}
                }
                mon.setPlotLimit(PLOT_LIMIT);
                nRep++;
            } catch (Exception e) {
                sim.println("Warning: no monitor for report " + report.getPresentationName());
            }
        }

        // --- Residual & time monitors ---
        String[] resid = {"Continuity", "Energy", "X-momentum", "Y-momentum", "Z-momentum", "Tke", "Sdr"};
        for (String r : resid) {
            try { ((ResidualMonitor) mm.getMonitor(r)).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}
        }
        try { ((IterationMonitor) mm.getMonitor("Iteration")).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}
        try { ((PhysicalTimeMonitor) mm.getMonitor("Physical Time")).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}

        sim.println("Created " + nRep + " report monitors and " + nMean + " field-mean monitors.");
    }

    // ---------------------------------------------------------------------
    // 9. STAGES  (API as in the recorded staged_setup.java)
    //   URANS : implicit unsteady SST k-omega, dt_URANS, to maxTime_URANS, innerIter_URANS
    //           (coupled-solver CFL left at default, as in the 2D v8 URANS runs)
    //   DES   : implicit unsteady SST k-omega IDDES, dt_DES, to maxTime_DES (absolute), innerIter_DES, CFL = DES_CFL
    // Staged objects: physics model manager, implicit unsteady solver, coupled implicit solver.
    // (User guide: stageable = physics models, solver settings + solver-associated stopping criteria,
    //  monitor update settings, region/boundary/interface settings.)
    // ---------------------------------------------------------------------
    private Stage[] createStages() {
        StageManager sm = sim.get(StageManager.class);
        PhysicsContinuum physics = ((PhysicsContinuum) sim.getContinuumManager().getContinuum("Physics 1"));
        CoupledImplicitSolver cSolver = ((CoupledImplicitSolver) sim.getSolverManager().getSolver(CoupledImplicitSolver.class));

        Stage stURANS = sm.createStage("Stage");
        stURANS.setPresentationName("URANS");
        Stage stDES = sm.createStage("Stage");
        stDES.setPresentationName("DES");
        try { sm.getStageTreeViewManager().getTreeView().get().setViewMode(ObjectTreeViewMode.Flat); } catch (Exception e) {}

        // --- mark staged objects while URANS is active (current setup = URANS) ---
        sm.setActiveStage(stURANS);
        sm.stage(true, new ArrayList<>(Arrays.<ClientServerObject>asList(physics.getModelManager(), cSolver)));

        // --- DES stage: model swap in the order recorded in staged_setup.java ---
        sm.setActiveStage(stDES);
        disableIfPresent(physics, ImplicitUnsteadyModel.class);
        disableIfPresent(physics, CoupledEnergyModel.class);
        disableIfPresent(physics, CoupledFlowModel.class);
        disableIfPresent(physics, WallDistanceModel.class);
        disableIfPresent(physics, KwAllYplusWallTreatment.class);
        disableIfPresent(physics, SstKwTurbModel.class);
        disableIfPresent(physics, KOmegaTurbulence.class);
        disableIfPresent(physics, RansTurbulenceModel.class);
        physics.enable(CoupledFlowModel.class);
        physics.enable(CoupledEnergyModel.class);
        physics.enable(ImplicitUnsteadyModel.class);
        physics.enable(DesTurbulenceModel.class);
        physics.enable(SstKwTurbDesModel.class);
        physics.enable(KwAllYplusWallTreatment.class);

        // IDDES formulation (default in recent versions; set explicitly if the option is exposed)
        Object desModel = physics.getModelManager().getModel(SstKwTurbDesModel.class);
        if (!setOptionAnywhere(desModel, "IDDES")) sim.println("Note: confirm SST K-Omega Detached Eddy > Formulation = IDDES.");
        if (DES_HYBRID_BCD) {
            Object flow = physics.getModelManager().getModel(CoupledFlowModel.class);
            if (!setOptionAnywhere(flow, "HYBRID_BCD")) sim.println("Note: set Coupled Flow > Discretization = Hybrid-BCD manually (DES stage).");
        }

        // stage the (recreated) Implicit Unsteady solver ONCE. Staging copies the current values to
        // every stage, so all stage-specific values are set afterwards, without re-staging.
        ImplicitUnsteadySolver uns = ((ImplicitUnsteadySolver) sim.getSolverManager().getSolver(ImplicitUnsteadySolver.class));
        sm.stage(true, new ArrayList<>(Arrays.<ClientServerObject>asList(uns)));

        // --- Stage values, set exactly as in the recorded test.java (no further staging calls) ---
        setStageValues(sm, stURANS, "URANS", "${timeStep_URANS}", "${maxTime_URANS}", "${innerIter_URANS}", Double.NaN);
        setStageValues(sm, stDES,   "DES",   "${timeStep_DES}",   "${maxTime_DES}",   "${innerIter_DES}",   DES_CFL);

        // leave URANS active (first stage of the workflow); DES values stay stored in the DES stage
        sm.setActiveStage(stURANS);
        return new Stage[] {stURANS, stDES};
    }

    // ---------------------------------------------------------------------
    // Per-stage solver values, following the recorded test.java (20.06.007):
    //   setActiveStage(stage) -> getSolver(ImplicitUnsteadySolver) -> time step, 2nd order ->
    //   create PhysicalTimeStoppingCriterion (maxTime) -> create InnerIterationStoppingCriterion
    //   -> getMaxIterations().getQuantity().setDefinition(innerIter)
    // If "create" is refused (criterion already present), the existing one is fetched by name instead.
    // ---------------------------------------------------------------------
    private void setStageValues(StageManager sm, Stage stage, String label, String dtDef, String timeDef,
                                String innerDef, double cfl) {
        sm.setActiveStage(stage);
        ImplicitUnsteadySolver solver = ((ImplicitUnsteadySolver) sim.getSolverManager().getSolver(ImplicitUnsteadySolver.class));
        solver.getTimeStep().setDefinition(dtDef);
        solver.getTimeDiscretizationOption().setSelected(TimeDiscretizationOption.Type.SECOND_ORDER);

        SolverStoppingCriterionManager m = solver.getSolverStoppingCriterionManager();

        PhysicalTimeStoppingCriterion pt = null;
        try { pt = m.create("star.common.PhysicalTimeStoppingCriterion"); } catch (Exception e) { pt = null; }
        if (pt == null) {
            try { pt = (PhysicalTimeStoppingCriterion) m.getSolverStoppingCriterion("Maximum Physical Time"); } catch (Exception e) { pt = null; }
        }
        if (pt != null) {
            pt.setIsUsed(true);
            pt.getMaximumTime().setDefinition(timeDef);
        } else {
            sim.println("Note: " + label + " stage: set Implicit Unsteady > Stopping Criteria > Maximum Physical Time = " + timeDef + " manually.");
        }

        InnerIterationStoppingCriterion ii = null;
        try { ii = m.create("star.common.InnerIterationStoppingCriterion"); } catch (Exception e) { ii = null; }
        if (ii == null) {
            try { ii = (InnerIterationStoppingCriterion) m.getSolverStoppingCriterion("Maximum Inner Iterations"); } catch (Exception e) { ii = null; }
        }
        if (ii != null) {
            ii.setIsUsed(true);
            ii.getMaxIterations().getQuantity().setDefinition(innerDef);
        } else {
            sim.println("Note: " + label + " stage: set Implicit Unsteady > Stopping Criteria > Maximum Inner Iterations = " + innerDef + " manually.");
        }

        CoupledImplicitSolver cSolver = ((CoupledImplicitSolver) sim.getSolverManager().getSolver(CoupledImplicitSolver.class));
        if (!Double.isNaN(cfl) && !tryCall(cSolver, "setCFL", new Class<?>[]{double.class}, cfl))
            sim.println("Note: " + label + " stage: set the coupled-solver CFL = " + cfl + " manually.");
        cSolver.setLeaveTemporaryStorage(true);

        sim.println(label + " stage set: dt = " + dtDef + ", max time = " + timeDef + ", inner iterations = " + innerDef
            + (Double.isNaN(cfl) ? "" : ", CFL = " + cfl));
    }

    // absolute physical time at which the IDDES stage starts
    private double desStartTime() { return MAXTIME_URANS; }

    private void disableIfPresent(PhysicsContinuum physics, Class<? extends Model> cls) {
        try { physics.disableModel(physics.getModelManager().getModel(cls)); } catch (Exception e) { /* not present */ }
    }

    // ---------------------------------------------------------------------
    // 10. SIMULATION OPERATIONS
    // ---------------------------------------------------------------------
    private SimDriverWorkflow createWorkflow(Stage stURANS, Stage stDES) {
        PhysicsContinuum physics = ((PhysicsContinuum) sim.getContinuumManager().getContinuum("Physics 1"));
        SimDriverWorkflow wf = sim.get(SimDriverWorkflowManager.class).createSimDriverWorkflow("Simulation Operations");

        wf.getBlocks().createBlock("star.automation.ClearSolutionAutomationBlock", "Clear Solution");

        SetActiveStageAutomationBlock setR = (SetActiveStageAutomationBlock) wf.getBlocks().createBlock("star.automation.SetActiveStageAutomationBlock", "Set Active Stage");
        setR.setStage(stURANS);
        wf.getBlocks().createBlock("star.automation.InitializeSolutionAutomationBlock", "Initialize Solution");
        SolvePhysics solveR = (SolvePhysics) wf.getBlocks().createBlock("star.common.SolvePhysics", "Solve Physics");
        solveR.getSimulationObjects().setQuery(null);
        solveR.getSimulationObjects().setObjects(physics);
        SaveSimulationAutomationBlock saveR = (SaveSimulationAutomationBlock) wf.getBlocks().createBlock("star.common.SaveSimulationAutomationBlock", "Save Simulation");
        saveR.setBaseFilename("VSC3D_URANS");
        saveR.setPostfixMode(FilenamePostfixMode.TIMESTEP);

        SetActiveStageAutomationBlock setD = (SetActiveStageAutomationBlock) wf.getBlocks().createBlock("star.automation.SetActiveStageAutomationBlock", "Set Active Stage");
        setD.setStage(stDES);
        SolvePhysics solveD = (SolvePhysics) wf.getBlocks().createBlock("star.common.SolvePhysics", "Solve Physics");
        solveD.getSimulationObjects().setQuery(null);
        solveD.getSimulationObjects().setObjects(physics);
        SaveSimulationAutomationBlock saveD = (SaveSimulationAutomationBlock) wf.getBlocks().createBlock("star.common.SaveSimulationAutomationBlock", "Save Simulation");
        saveD.setBaseFilename("VSC3D_IDDES");
        saveD.setPostfixMode(FilenamePostfixMode.TIMESTEP);

        sim.get(SimDriverWorkflowManager.class).setSelectedWorkflow(wf);   // as recorded: makes it the active sequence (needed for -batch)
        return wf;
    }

    // reflection helpers for options/values whose API name differs between versions
    private boolean setOptionAnywhere(Object owner, String constant) {
        for (java.lang.reflect.Method g : owner.getClass().getMethods()) {
            if (g.getParameterCount() != 0 || !g.getName().startsWith("get") || !g.getName().endsWith("Option")) continue;
            try {
                Object opt = g.invoke(owner);
                if (opt != null && setEnumOptionAny(opt, constant)) return true;
            } catch (Exception e) { /* next */ }
        }
        return false;
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    private boolean setEnumOptionAny(Object option, String constant) {
        for (java.lang.reflect.Method m : option.getClass().getMethods()) {
            if ((m.getName().equals("setSelected") || m.getName().equals("setSelectedElement"))
                    && m.getParameterCount() == 1 && m.getParameterTypes()[0].isEnum()) {
                try { m.invoke(option, Enum.valueOf((Class<Enum>) m.getParameterTypes()[0], constant)); return true; }
                catch (Exception e) { /* constant not in this enum */ }
            }
        }
        return false;
    }

    // ---------------------------------------------------------------------
    // HELPERS
    // ---------------------------------------------------------------------
    private NamedObject getPartByName(String name) {
        for (Part p : sim.getPartManager().getObjects()) if (p.getPresentationName().equals(name)) return p;
        return null;
    }

    private FieldFunction getFieldFunction(String key) {
        if (ffMap.containsKey(key)) return ffMap.get(key);
        try { return sim.getFieldFunctionManager().getFunction(key); } catch (Exception e) { return null; }
    }

    private void createVolumeReport(String reportName, String funcKey, String[] partNames) {
        try {
            VolumeIntegralReport r = sim.getReportManager().createReport(VolumeIntegralReport.class);
            r.setPresentationName(reportName);
            FieldFunction ff = getFieldFunction(funcKey);
            if (ff != null) r.setFieldFunction(ff);
            else sim.println("Warning: field function '" + funcKey + "' missing for " + reportName);
            setReportParts(r, partNames);
        } catch (Exception e) {
            sim.println("Error generating volume report (" + reportName + "): " + e.getMessage());
        }
    }

    private void createSurfaceReport(String reportName, String funcKey, String[] partNames) {
        try {
            SurfaceIntegralReport r = sim.getReportManager().createReport(SurfaceIntegralReport.class);
            r.setPresentationName(reportName);
            FieldFunction ff = getFieldFunction(funcKey);
            if (ff != null) r.setFieldFunction(ff);
            else sim.println("Warning: field function '" + funcKey + "' missing for " + reportName);
            setReportParts(r, partNames);
        } catch (Exception e) {
            sim.println("Error generating surface report (" + reportName + "): " + e.getMessage());
        }
    }

    private void setReportParts(Report report, String[] partNames) {
        List<NamedObject> list = new ArrayList<>();
        for (String n : partNames) {
            NamedObject p = getPartByName(n);
            if (p != null) list.add(p);
            else sim.println("Warning: part '" + n + "' not found for " + report.getPresentationName());
        }
        if (list.isEmpty()) return;
        NamedObject[] arr = list.toArray(new NamedObject[0]);
        if (report instanceof VolumeIntegralReport)       ((VolumeIntegralReport) report).getParts().setObjects(arr);
        else if (report instanceof SurfaceIntegralReport) ((SurfaceIntegralReport) report).getParts().setObjects(arr);
    }

    private void buildFunc(String name, int type, Dimensions d, String def) {
        try {
            UserFieldFunction ff = sim.getFieldFunctionManager().createFieldFunction();
            if (type == 0)      ff.getTypeOption().setSelected(FieldFunctionTypeOption.Type.SCALAR);
            else if (type == 1) ff.getTypeOption().setSelected(FieldFunctionTypeOption.Type.VECTOR);
            else if (type == 2) ff.getTypeOption().setSelected(FieldFunctionTypeOption.Type.SYMMETRIC_TENSOR);
            ff.setPresentationName(name);
            ff.setFunctionName(name);
            ff.setDimensions(d);
            ff.setDefinition(def);
            ffMap.put(name, ff);
        } catch (Exception e) {
            sim.println("Warning: could not create field function " + name + ": " + e.getMessage());
        }
    }
}