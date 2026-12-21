// Simcenter STAR-CCM+ v2510 20.06.007
// automated setup for 2D vortex shedding cylinder, URANS (SST k-omega)
// includes method for Force decomposition method, nested CVs (CV1-CV7)
// generated using Claude, tidied up from previous versions.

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
import star.energy.*;
import star.meshing.*;
import star.vis.*;

public class simSetup_v8 extends StarMacro {

    // =====================================================================
    // USER SETTINGS
    // =====================================================================
    // --- Mesh & names ---
    private static final String MESH_FILE = "mesh_2D_VSC_7_med.ccm";  // medium mesh, see mesh/unstructured/ (edit the path for your machine)
    private static final String   REGION_NAME   = "Fluid";
    private static final String   INLET_NAME    = "inlet";
    private static final String   WALL_NAME     = "cylinder";

    // --- Flow ---
    private static final double T_INF  = 300.0;     // K
    private static final double V_INF  = 0.2196;     // m/s Re 5000 -> 7.844 | Re 140 -> 0.2196
    private static final double SUTH_C = 110.56;    // K

    // --- Geometry / force reference ---
    private static final double D_REF = 0.01;       // m, cylinder diameter
    private static final double DEPTH = 1.0;        // m, STAR 2D depth -> A_ref = D_REF * DEPTH

    // --- Time ---
    private static final double DT          = 0.0025;    // s
    private static final double MAX_TIME    = 8.0;      // s
    private static final double MEAN_WINDOW = 3.0;      // s  field means over the last MEAN_WINDOW s
    private static final int    INNER_ITER  = 5;        // max inner iterations per time step

    // --- Freestream probe ---
    private static final double[] PROBE_XYZ = {-0.3, 0.3, 0.0};   // m

    // --- Nested CVs (CV1-CV7): single source for formulas, thresholds & planes ---
    private static final double[] CV_XMIN = {-0.1, -0.1, -0.1, -0.1, -0.1, -0.1, -0.1};
    private static final double[] CV_XMAX = {0.02, 0.05, 0.1,  0.15, 0.2,  0.3,  0.5};
    private static final double[] CV_YMIN = {-0.1, -0.1, -0.1, -0.1, -0.1, -0.1, -0.1};
    private static final double[] CV_YMAX = { 0.1,  0.1,  0.1,  0.1,  0.1,  0.1,  0.1};
    private static final int    N_SHARED_LEFT    = 7;              // CVs 1..N share one left line
    private static final String SHARED_LEFT_NAME = "left_cv1_7";

    // --- Monitors ---
    private static final int PLOT_LIMIT = 200000;
    // =====================================================================

    private static final int N_CV = CV_XMAX.length;

    private Simulation sim;
    private Map<String, FieldFunction> ffMap = new HashMap<>();

    public void execute() {
        sim = getActiveSimulation();

        validateSettings();

        sim.println("Step 1: Importing mesh & setting up Physics Continuum...");
        setupPhysics();

        sim.println("Step 2: Adding Global Parameters...");
        createParameters();

        sim.println("Step 3: Creating Point Probe & Freestream Reports...");
        createPointProbe();
        createFreestreamReports();

        sim.println("Step 4: Generating Field Functions...");
        createFormulas();

        sim.println("Step 5: Applying Parameters to Conditions & Solver...");
        applyParametersToPhysics();

        sim.println("Step 6: Creating Derived Parts (Thresholds & Planes)...");
        createDerivedParts();

        sim.println("Step 7: Creating Reports...");
        createRemainingReports();

        sim.println("Step 8: Creating Monitors...");
        createMonitors();

        sim.println("Setup complete. dt = " + DT + " s, run to " + MAX_TIME + " s ("
            + Math.round(MAX_TIME / DT) + " steps), field means over last " + MEAN_WINDOW + " s.");
    }

    // ---------------------------------------------------------------------
    // 0. CHECKS
    // ---------------------------------------------------------------------
    private void validateSettings() {
        if (CV_XMIN.length != N_CV || CV_YMIN.length != N_CV || CV_YMAX.length != N_CV)
            throw new IllegalStateException("CV_XMIN/XMAX/YMIN/YMAX must all have the same length.");
        for (int i = 0; i < N_CV; i++) {
            if (CV_XMAX[i] <= CV_XMIN[i] || CV_YMAX[i] <= CV_YMIN[i])
                throw new IllegalStateException("CV" + (i + 1) + " has max <= min.");
        }
        if (N_SHARED_LEFT < 1 || N_SHARED_LEFT > N_CV)
            throw new IllegalStateException("N_SHARED_LEFT must be between 1 and " + N_CV + ".");
        for (int i = 1; i < N_SHARED_LEFT; i++) {
            if (CV_XMIN[i] != CV_XMIN[0] || CV_YMIN[i] != CV_YMIN[0] || CV_YMAX[i] != CV_YMAX[0])
                throw new IllegalStateException("CV" + (i + 1) + " xMin/yMin/yMax differ from CV1; CV1-CV"
                    + N_SHARED_LEFT + " cannot share left boundary '" + SHARED_LEFT_NAME + "'.");
        }
        if (MEAN_WINDOW <= 0 || MEAN_WINDOW > MAX_TIME)
            throw new IllegalStateException("MEAN_WINDOW must be in (0, MAX_TIME].");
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

        PhysicsContinuum physics = ((PhysicsContinuum) sim.getContinuumManager().getContinuum("Physics 1"));
        physics.enable(TwoDimensionalModel.class);
        physics.enable(SingleComponentGasModel.class);
        physics.enable(CoupledFlowModel.class);
        physics.enable(ConstantDensityModel.class);
        physics.enable(CoupledEnergyModel.class);
        physics.enable(ImplicitUnsteadyModel.class);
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
        dt.setPresentationName("timeStep");
        dt.setDimensions(Dimensions.Builder().time(1).build());
        dt.getQuantity().setValueAndUnits(DT, sec);

        ScalarGlobalParameter maxTime = (ScalarGlobalParameter) gpm.createGlobalParameter(ScalarGlobalParameter.class, "Scalar");
        maxTime.setPresentationName("maxTime");
        maxTime.setDimensions(Dimensions.Builder().time(1).build());
        maxTime.getQuantity().setValueAndUnits(MAX_TIME, sec);
    }

    // ---------------------------------------------------------------------
    // 3. PROBE + FREESTREAM REPORTS
    // ---------------------------------------------------------------------
    private void createPointProbe() {
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        Units mUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().length(1).build());

        PointPart point = sim.getPartManager().createPointPart(new ArrayList<>(Collections.<NamedObject>emptyList()), new DoubleVector(new double[] {0.0, 0.0, 0.0}), null);
        point.setPresentationName("Freestream_Probe");
        point.getPointCoordinate().setCoordinate(mUnits, mUnits, mUnits, new DoubleVector(PROBE_XYZ));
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
    // 4. FIELD FUNCTIONS  (formulation unchanged from v7, except aphi_vol dimensions)
    // ---------------------------------------------------------------------
    private void createFormulas() {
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
        buildFunc("ek_vol", 0, dim(1,-1,-2), "0.5 * ${Density} * (pow($${PerturbationVelocity}[0], 2) + pow($${PerturbationVelocity}[1], 2))");
        buildFunc("theta_vol", 0, dim(1,-1,-3), "0.0");
        buildFunc("phi_vol", 0, dim(1,-1,-2), "${Density} * ${deltaEnergy}");
        buildFunc("phi_flux", 0, dim(1,0,-3), "dot(${Density} * ${deltaEnergy} * $${Velocity}, $${Normal})");
        // FIX (v7): energy density -> time^-2 (v7 declared time^-3)
        buildFunc("aphi_vol", 0, dim(1,-1,-2), "(${Tinf} / ${TotalTemperature}) * ${Density} * ${deltaEnergy}");
        buildFunc("aphi_flux", 0, dim(1,0,-3), "dot((${Tinf} / ${TotalTemperature}) * ${Density} * ${deltaEnergy} * $${Velocity}, $${Normal})");

        // --- Enthalpy formulation ---
        buildFunc("enthalpy_storage_vol", 0, dim(1,-1,-2), "(${Density} * ${SpecificHeat} * (${Temperature} - ${FreestreamTemperature})) + (0.5 * ${Density} * mag2($${PerturbationVelocity}))");
        buildFunc("enth_flux_enthalpy", 0, dim(1,0,-3), "dot(${h0_defect_rho} * $${Velocity}, $${Normal})");
        buildFunc("enth_flux_pressure", 0, dim(1,0,-3), "dot((-1.0) * (${AbsolutePressure} - ${FreestreamAbsolutePressure}) * $${Vinf}, $${Normal})");
        buildFunc("enth_flux_viscous", 0, dim(1,0,-3), "dot((-1.0) * dotVector($$${Tshear}, $${PerturbationVelocity}), $${Normal})");

        // --- Exergy quantities ---
        buildFunc("ANablaT", 0, dim(1,-1,-3), "${Tinf} * ${ThermalConductivity} * (1 / ${Temperature} * (pow(grad(${Temperature})[0], 2) + pow(grad(${Temperature})[1], 2)))");

        // --- Tensors & base vectors ---
        buildFunc("PerturbationVelocity", 1, dim(0,1,-1), "$${Velocity} - $${Vinf}");
        buildFunc("Tshear", 2, dim(1,-1,-2),
            "[ (2.0 * ${EffectiveViscosity} * $${U_VelocityGrad}[0]) - ((2.0 / 3.0) * ${Density} * ${TurbulentKineticEnergy}) ; "
          + "(2.0 * ${EffectiveViscosity} * 0.5 * ($${U_VelocityGrad}[1] + $${V_VelocityGrad}[0])), "
          + "(2.0 * ${EffectiveViscosity} * $${V_VelocityGrad}[1]) - ((2.0 / 3.0) * ${Density} * ${TurbulentKineticEnergy}) ; "
          + "0.0, 0.0, 0.0 ]");

        // --- Mechanical energy components (fluxes) ---
        buildFunc("xth_flux", 0, dim(1,0,-3), "dot(${MassSpec} * $${Velocity}, $${Normal})");
        buildFunc("etp_flux", 0, dim(1,0,-3), "dot((0.5 * ${Density} * (pow($${PerturbationVelocity}[0], 2) + pow($${PerturbationVelocity}[1], 2)) * $${Velocity}) + (${StaticPressure} * $${PerturbationVelocity}) - [($$${Tshear}[0,0] * $${PerturbationVelocity}[0] + $$${Tshear}[0,1] * $${PerturbationVelocity}[1]), ($$${Tshear}[0,1] * $${PerturbationVelocity}[0] + $$${Tshear}[1,1] * $${PerturbationVelocity}[1]), 0.0], $${Normal})");

        // --- x-components as volume fields (for field means) ---
        buildFunc("ep_vol", 0, dim(1,0,-3), "${StaticPressure} * $${PerturbationVelocity}[0]");
        buildFunc("ea_vol", 0, dim(1,0,-3), "0.5 * ${Density} * pow($${PerturbationVelocity}[0], 2) * $${Velocity}[0]");
        buildFunc("ev_vol", 0, dim(1,0,-3), "0.5 * ${Density} * pow($${PerturbationVelocity}[1], 2) * $${Velocity}[0]");
        buildFunc("xth_vol", 0, dim(1,0,-3), "${MassSpec} * $${Velocity}[0]");
        buildFunc("etau_vol", 0, dim(1,0,-3), "($$${Tshear}[0,0] * $${PerturbationVelocity}[0] + $$${Tshear}[0,1] * $${PerturbationVelocity}[1])");
        buildFunc("etp_vol", 0, dim(1,0,-3), "(0.5 * ${Density} * (pow($${PerturbationVelocity}[0], 2) + pow($${PerturbationVelocity}[1], 2)) * $${Velocity}[0]) + (${StaticPressure} * $${PerturbationVelocity}[0]) - ($$${Tshear}[0,0] * $${PerturbationVelocity}[0] + $$${Tshear}[0,1] * $${PerturbationVelocity}[1])");

        // --- CV box indicators (nested) ---
        for (int i = 0; i < N_CV; i++) {
            String n = "cv" + (i + 1);
            String xC = "$$Position[0] >= " + CV_XMIN[i] + " && $$Position[0] <= " + CV_XMAX[i];
            String yC = "$$Position[1] >= " + CV_YMIN[i] + " && $$Position[1] <= " + CV_YMAX[i];
            buildFunc("box_" + n,   0, dimless(), "(" + xC + " && " + yC + ") ? 1.0 : 0.0");
            buildFunc("box_x_" + n, 0, dimless(), "(" + xC + ") ? 1.0 : 0.0");
            buildFunc("box_y_" + n, 0, dimless(), "(" + yC + ") ? 1.0 : 0.0");
        }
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

        ImplicitUnsteadySolver solver = ((ImplicitUnsteadySolver) sim.getSolverManager().getSolver(ImplicitUnsteadySolver.class));
        solver.getTimeStep().setDefinition("${timeStep}");
        solver.getTimeDiscretizationOption().setSelected(TimeDiscretizationOption.Type.SECOND_ORDER);

        CoupledImplicitSolver cSolver = ((CoupledImplicitSolver) sim.getSolverManager().getSolver(CoupledImplicitSolver.class));
        cSolver.setLeaveTemporaryStorage(true);   // keeps U/V_VelocityGrad for Tshear

        SolverStoppingCriterionManager scm = sim.getSolverStoppingCriterionManager();
        ((PhysicalTimeStoppingCriterion) scm.getSolverStoppingCriterion("Maximum Physical Time")).getMaximumTime().setDefinition("${maxTime}");
        ((StepStoppingCriterion) scm.getSolverStoppingCriterion("Maximum Steps")).setIsUsed(false);
        ((AbortFileStoppingCriterion) scm.getSolverStoppingCriterion("Stop File")).setIsUsed(false);
        try {
            ((InnerIterationStoppingCriterion) scm.getSolverStoppingCriterion("Maximum Inner Iterations")).setMaximumNumberInnerIterations(INNER_ITER);
        } catch (Exception e) {
            sim.println("Warning: could not set Maximum Inner Iterations; check it manually.");
        }
    }

    // ---------------------------------------------------------------------
    // 6. DERIVED PARTS
    // ---------------------------------------------------------------------
    private void createDerivedParts() {
        Region region = sim.getRegionManager().getRegion(REGION_NAME);
        Units mUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().length(1).build());
        Units dimlessUnits = sim.getUnitsManager().getPreferredUnits(Dimensions.Builder().build());
        LabCoordinateSystem cs = sim.getCoordinateSystemManager().getLabCoordinateSystem();

        for (int i = 0; i < N_CV; i++) {
            String n = "cv" + (i + 1);
            makeThreshold(region, dimlessUnits, "box_" + n, n);
            ThresholdPart threshX = makeThreshold(region, dimlessUnits, "box_x_" + n, "thresh_x_" + n);
            ThresholdPart threshY = makeThreshold(region, dimlessUnits, "box_y_" + n, "thresh_y_" + n);

            buildPlaneSection(threshX, cs, mUnits, "bot_" + n,   new double[]{0.0, CV_YMIN[i], 0.0}, new double[]{0.0, -1.0, 0.0});
            buildPlaneSection(threshX, cs, mUnits, "top_" + n,   new double[]{0.0, CV_YMAX[i], 0.0}, new double[]{0.0,  1.0, 0.0});
            buildPlaneSection(threshY, cs, mUnits, "right_" + n, new double[]{CV_XMAX[i], 0.0, 0.0}, new double[]{1.0,  0.0, 0.0});

            // Left line: CV1..N_SHARED_LEFT share one (built on CV1); later CVs get their own
            if (i == 0 || i >= N_SHARED_LEFT) {
                buildPlaneSection(threshY, cs, mUnits, leftPartName(i), new double[]{CV_XMIN[i], 0.0, 0.0}, new double[]{-1.0, 0.0, 0.0});
            }
        }
    }

    private String leftPartName(int i) {
        return (i < N_SHARED_LEFT) ? SHARED_LEFT_NAME : "left_cv" + (i + 1);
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
    // 7. REPORTS
    // ---------------------------------------------------------------------
    private void createRemainingReports() {
        String[] volParts = new String[N_CV];
        String[] botParts = new String[N_CV], topParts = new String[N_CV], rightParts = new String[N_CV];
        Set<String> leftSet = new LinkedHashSet<>();
        for (int i = 0; i < N_CV; i++) {
            volParts[i]   = "cv" + (i + 1);
            botParts[i]   = "bot_cv" + (i + 1);
            topParts[i]   = "top_cv" + (i + 1);
            rightParts[i] = "right_cv" + (i + 1);
            leftSet.add(leftPartName(i));
        }
        String[] leftParts = leftSet.toArray(new String[0]);

        // --- 2D "volume" (area) integrals ---
        String[][] volMetrics = {
            {"massspec_vol", "MassSpec"},
            {"anabla_vol", "ANablaT"},
            {"ek_vol", "ek_vol"},
            {"theta_vol", "theta_vol"},
            {"enth_storage_vol", "enthalpy_storage_vol"},
            {"phi_vol", "phi_vol"},
            {"aphi_vol", "aphi_vol"}
        };
        for (String[] m : volMetrics) createAreaReport(m[0], m[1], volParts);

        // --- 2D "surface" (line) integrals ---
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
            createLineReport(m[0] + "_bot",   m[1], botParts);
            createLineReport(m[0] + "_top",   m[1], topParts);
            createLineReport(m[0] + "_right", m[1], rightParts);
            createLineReport(m[0] + "_left",  m[1], leftParts);
        }

        // --- Forces & coefficients ---
        try {
            Boundary wall = sim.getRegionManager().getRegion(REGION_NAME).getBoundaryManager().getBoundary(WALL_NAME);
            Units uArea = sim.getUnitsManager().getObject("m^2");
            Units uPa   = sim.getUnitsManager().getObject("Pa");
            double aRef = D_REF * DEPTH;

            ForceReport drag = sim.getReportManager().createReport(ForceReport.class);
            drag.setPresentationName("drag");
            drag.getDirection().setComponents(1.0, 0.0, 0.0);
            drag.getParts().setObjects(wall);

            ForceReport lift = sim.getReportManager().createReport(ForceReport.class);
            lift.setPresentationName("lift");
            lift.getDirection().setComponents(0.0, 1.0, 0.0);
            lift.getParts().setObjects(wall);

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

        int startTS = (int) Math.round((MAX_TIME - MEAN_WINDOW) / DT);
        int stopTS  = (int) Math.round(MAX_TIME / DT);
        sim.println("Field means: time steps " + startTS + " -> " + stopTS);

        // --- Field means ---
        String[] meanVars = {
            "ea_vol", "ev_vol", "ep_vol", "etau_vol", "xth_vol",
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
                if (report instanceof SurfaceIntegralReport || report instanceof LineIntegralReport) {
                    try { mon.getValueType().setSelected(ReportMonitorValueType.Type.PartValue); } catch (Exception ex) {}
                }
                mon.setPlotLimit(PLOT_LIMIT);
                nRep++;
            } catch (Exception e) {
                sim.println("Warning: no monitor for report " + report.getPresentationName());
            }
        }

        // --- Residual & time monitors (each independently, so one missing name does not skip the rest) ---
        String[] resid = {"Continuity", "Energy", "X-momentum", "Y-momentum", "Tke", "Sdr"};
        for (String r : resid) {
            try { ((ResidualMonitor) mm.getMonitor(r)).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}
        }
        try { ((IterationMonitor) mm.getMonitor("Iteration")).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}
        try { ((PhysicalTimeMonitor) mm.getMonitor("Physical Time")).setPlotLimit(PLOT_LIMIT); } catch (Exception e) {}

        sim.println("Created " + nRep + " report monitors and " + nMean + " field-mean monitors.");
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

    // 2D: region is a surface, so a "volume" integral is a SurfaceIntegralReport (area integral)
    private void createAreaReport(String reportName, String funcKey, String[] partNames) {
        try {
            SurfaceIntegralReport r = sim.getReportManager().createReport(SurfaceIntegralReport.class);
            r.setPresentationName(reportName);
            FieldFunction ff = getFieldFunction(funcKey);
            if (ff != null) r.setFieldFunction(ff);
            else sim.println("Warning: field function '" + funcKey + "' missing for " + reportName);
            setReportParts(r, partNames);
        } catch (Exception e) {
            sim.println("Error generating area report (" + reportName + "): " + e.getMessage());
        }
    }

    // 2D: CV boundaries are lines, so fluxes are LineIntegralReports
    private void createLineReport(String reportName, String funcKey, String[] partNames) {
        try {
            LineIntegralReport r = sim.getReportManager().createReport(LineIntegralReport.class);
            r.setPresentationName(reportName);
            FieldFunction ff = getFieldFunction(funcKey);
            if (ff != null) r.setFieldFunction(ff);
            else sim.println("Warning: field function '" + funcKey + "' missing for " + reportName);
            setReportParts(r, partNames);
        } catch (Exception e) {
            sim.println("Error generating line report (" + reportName + "): " + e.getMessage());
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
        if (report instanceof SurfaceIntegralReport)   ((SurfaceIntegralReport) report).getParts().setObjects(arr);
        else if (report instanceof LineIntegralReport) ((LineIntegralReport) report).getParts().setObjects(arr);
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