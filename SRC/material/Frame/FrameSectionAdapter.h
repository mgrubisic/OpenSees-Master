//===----------------------------------------------------------------------===//
//
// FrameSectionAdapter: wraps any classic OpenSees SectionForceDeformation
// (e.g. ElasticSection3d, FiberSection3d, SectionAggregator) as a FrameSection
// so it can be used seamlessly with ExactFrame3d, MixedFrame3d, PrismFrame3d,
// ForceFrame3d, and ShearFrame3d.
//
//===----------------------------------------------------------------------===//
#pragma once

#include <FrameSection.h>
#include <classTags.h>
#include <memory>

namespace OpenSees {

class FrameSectionAdapter : public FrameSection {
  public:
    FrameSectionAdapter();
    explicit FrameSectionAdapter(SectionForceDeformation &inner);
    FrameSectionAdapter(const FrameSectionAdapter &other);
    ~FrameSectionAdapter() override;

    const char *getClassType() const override { return "FrameSectionAdapter"; }

    int setTrialSectionDeformation(const Vector &def) override;
    const Vector &getSectionDeformation() override;
    const Vector &getStressResultant() override;
    const Matrix &getSectionTangent() override;
    const Matrix &getInitialTangent() override;
    const Matrix &getSectionFlexibility() override;
    const Matrix &getInitialFlexibility() override;

    double getRho() override;
    int getIntegral(Field field, State state, double &value) const override;

    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;

    FrameSection *getFrameCopy() override;
    const ID &getType() override;
    int getOrder() const override;

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker) override;

    void Print(OPS_Stream &s, int flag) override;

    Response *setResponse(const char **argv, int argc, OPS_Stream &s) override;
    int getResponse(int responseID, Information &info) override;

    int setParameter(const char **argv, int argc, Parameter &param) override;
    int updateParameter(int paramID, Information &info) override;
    int activateParameter(int paramID) override;
    const Vector &getStressResultantSensitivity(int gradIndex, bool conditional) override;
    const Matrix &getSectionTangentSensitivity(int gradIndex) override;
    const Matrix &getInitialTangentSensitivity(int gradIndex) override;
    int commitSensitivity(const Vector &defSens, int gradIndex, int numGrads) override;

    // Convenience helper: returns a FrameSection* (casting directly if already
    // a FrameSection, or wrapping in a FrameSectionAdapter otherwise).
    // Caller gets a fresh copy owned by the caller.
    static FrameSection *wrapOrCopy(SectionForceDeformation *sec);

  private:
    SectionForceDeformation *wrapped;
};

} // namespace OpenSees
