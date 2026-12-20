/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */
//
// 9-node quadratic NURBS / Isogeometric Reissner-Mindlin shell element
// (IGAShellMITC9) with drilling degree of freedom.
// Adapted from Xara / Tesser & Talledo MITC9 shell with clean quadratic
// rational B-spline (NURBS) basis functions on a 3x3 control net.
//
#ifndef IGAShellMITC9_h
#define IGAShellMITC9_h

#include <array>
#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <SectionForceDeformation.h>

class IGAShellMITC9 : public Element {
  public:
    IGAShellMITC9();
    IGAShellMITC9(int tag,
                  int node1, int node2, int node3,
                  int node4, int node5, int node6,
                  int node7, int node8, int node9,
                  SectionForceDeformation &theMaterial,
                  const std::array<double, 9> &weights = {1, 1, 1, 1, 1, 1, 1, 1, 1});
    ~IGAShellMITC9() override;

    const char *getClassType() const override { return "IGAShellMITC9"; }

    int getNumExternalNodes() const override;
    const ID &getExternalNodes() override;
    Node **getNodePtrs() override;
    int getNumDOF() override;

    void setDomain(Domain *theDomain) override;
    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;
    int update() override;

    void Print(OPS_Stream &s, int flag) override;

    const Matrix &getTangentStiff() override;
    const Matrix &getInitialStiff() override;
    const Matrix &getMass() override;

    void zeroLoad() override;
    int addLoad(ElementalLoad *theLoad, double loadFactor) override;
    int addInertiaLoadToUnbalance(const Vector &accel) override;

    const Vector &getResistingForce() override;
    const Vector &getResistingForceIncInertia() override;

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker) override;

    Response *setResponse(const char **argv, int argc, OPS_Stream &output) override;
    int getResponse(int responseID, Information &eleInfo) override;

  private:
    static constexpr int NEN     = 9;
    static constexpr int NDF     = 6;
    static constexpr int NDOF    = 54;
    static constexpr int NGAUSS  = 9;
    static constexpr int NSTRESS = 8;

    static constexpr double gp1d[3] = {-0.77459666924148337704, 0.0, 0.77459666924148337704};
    static constexpr double gw1d[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};

    ID connectedExternalNodes;
    Node *nodePointers[NEN];
    SectionForceDeformation *materialPointers[NGAUSS];
    std::array<double, NEN> cpWeights;

    double Ktt;
    double xl[2][NEN];
    double g1[3];
    double g2[3];
    double g3[3];

    Matrix stiff;
    Vector resid;
    Matrix mass;

    Vector *load;
    Matrix *Ki;

    void computeBasis();
    void shape2dNURBS(double xi, double eta, double shp[3][NEN], double &xsj) const;
    void formInertiaTerms(int tangFlag);
    void formResidAndTangent(int tang_flag);

    void computeBdrill(int node, const double shp[3][NEN], double Bdrill[6]) const;
    void computeBmembrane(int node, const double shp[3][NEN], Matrix &Bmembrane) const;
    void computeBbend(int node, const double shp[3][NEN], Matrix &Bbend) const;
    void computeBshear(int node, const double shp[3][NEN], Matrix &Bshear) const;
    void assembleB(const Matrix &Bmembrane, const Matrix &Bbend,
                   const Matrix &Bshear, Matrix &B) const;
};

#endif
