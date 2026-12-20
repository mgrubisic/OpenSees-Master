#include <FrameSectionAdapter.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <Parameter.h>
#include <Response.h>

using namespace OpenSees;

FrameSectionAdapter::FrameSectionAdapter()
  : FrameSection(0, SEC_TAG_FrameSectionAdapter, 0.0, false),
    wrapped(nullptr)
{}

FrameSectionAdapter::FrameSectionAdapter(SectionForceDeformation &inner)
  : FrameSection(inner.getTag(), SEC_TAG_FrameSectionAdapter, inner.getRho(), inner.getRho() != 0.0),
    wrapped(inner.getCopy())
{}

FrameSectionAdapter::FrameSectionAdapter(const FrameSectionAdapter &other)
  : FrameSection(other.getTag(), SEC_TAG_FrameSectionAdapter,
                 other.wrapped ? other.wrapped->getRho() : 0.0,
                 other.wrapped && other.wrapped->getRho() != 0.0),
    wrapped(other.wrapped ? other.wrapped->getCopy() : nullptr)
{}

FrameSectionAdapter::~FrameSectionAdapter()
{
  delete wrapped;
  wrapped = nullptr;
}

FrameSection *
FrameSectionAdapter::wrapOrCopy(SectionForceDeformation *sec)
{
  if (sec == nullptr)
    return nullptr;
  if (auto *fs = dynamic_cast<FrameSection *>(sec))
    return fs->getFrameCopy();
  return new FrameSectionAdapter(*sec);
}

int FrameSectionAdapter::setTrialSectionDeformation(const Vector &def)
{
  return wrapped ? wrapped->setTrialSectionDeformation(def) : -1;
}

const Vector &FrameSectionAdapter::getSectionDeformation()
{
  return wrapped->getSectionDeformation();
}

const Vector &FrameSectionAdapter::getStressResultant()
{
  return wrapped->getStressResultant();
}

const Matrix &FrameSectionAdapter::getSectionTangent()
{
  return wrapped->getSectionTangent();
}

const Matrix &FrameSectionAdapter::getInitialTangent()
{
  return wrapped->getInitialTangent();
}

const Matrix &FrameSectionAdapter::getSectionFlexibility()
{
  return wrapped->getSectionFlexibility();
}

const Matrix &FrameSectionAdapter::getInitialFlexibility()
{
  return wrapped->getInitialFlexibility();
}

double FrameSectionAdapter::getRho()
{
  return wrapped ? wrapped->getRho() : 0.0;
}

int FrameSectionAdapter::getIntegral(Field field, State state, double &value) const
{
  if (field == Field::Density && wrapped != nullptr) {
    double rho = wrapped->getRho();
    if (rho != 0.0) {
      value = rho;
      return 0;
    }
  }
  return FrameSection::getIntegral(field, state, value);
}

int FrameSectionAdapter::commitState() { return wrapped ? wrapped->commitState() : 0; }
int FrameSectionAdapter::revertToLastCommit() { return wrapped ? wrapped->revertToLastCommit() : 0; }
int FrameSectionAdapter::revertToStart() { return wrapped ? wrapped->revertToStart() : 0; }

FrameSection *FrameSectionAdapter::getFrameCopy()
{
  return new FrameSectionAdapter(*this);
}

const ID &FrameSectionAdapter::getType() { return wrapped->getType(); }
int FrameSectionAdapter::getOrder() const { return wrapped ? wrapped->getOrder() : 0; }

int FrameSectionAdapter::sendSelf(int commitTag, Channel &theChannel)
{
  int dataTag = this->getDbTag();
  ID idData(3);
  idData(0) = this->getTag();
  idData(1) = wrapped ? wrapped->getClassTag() : 0;
  int matDbTag = wrapped ? wrapped->getDbTag() : 0;
  if (wrapped && matDbTag == 0) {
    matDbTag = theChannel.getDbTag();
    if (matDbTag != 0)
      wrapped->setDbTag(matDbTag);
  }
  idData(2) = matDbTag;
  int res = theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0)
    return res;
  if (wrapped)
    res += wrapped->sendSelf(commitTag, theChannel);
  return res;
}

int FrameSectionAdapter::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int dataTag = this->getDbTag();
  ID idData(3);
  int res = theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0)
    return res;
  this->setTag(idData(0));
  int clsTag = idData(1);
  int dbTag  = idData(2);
  if (clsTag != 0) {
    if (wrapped == nullptr || wrapped->getClassTag() != clsTag) {
      delete wrapped;
      wrapped = theBroker.getNewSection(clsTag);
    }
    if (wrapped == nullptr)
      return -1;
    wrapped->setDbTag(dbTag);
    res += wrapped->recvSelf(commitTag, theChannel, theBroker);
  }
  return res;
}

void FrameSectionAdapter::Print(OPS_Stream &s, int flag)
{
  if (wrapped)
    wrapped->Print(s, flag);
}

Response *FrameSectionAdapter::setResponse(const char **argv, int argc, OPS_Stream &s)
{
  return wrapped ? wrapped->setResponse(argv, argc, s) : nullptr;
}

int FrameSectionAdapter::getResponse(int responseID, Information &info)
{
  return wrapped ? wrapped->getResponse(responseID, info) : -1;
}

int FrameSectionAdapter::setParameter(const char **argv, int argc, Parameter &param)
{
  return wrapped ? wrapped->setParameter(argv, argc, param) : -1;
}

int FrameSectionAdapter::updateParameter(int paramID, Information &info)
{
  return wrapped ? wrapped->updateParameter(paramID, info) : -1;
}

int FrameSectionAdapter::activateParameter(int paramID)
{
  return wrapped ? wrapped->activateParameter(paramID) : -1;
}

const Vector &FrameSectionAdapter::getStressResultantSensitivity(int gradIndex, bool conditional)
{
  return wrapped->getStressResultantSensitivity(gradIndex, conditional);
}

const Matrix &FrameSectionAdapter::getSectionTangentSensitivity(int gradIndex)
{
  return wrapped->getSectionTangentSensitivity(gradIndex);
}

const Matrix &FrameSectionAdapter::getInitialTangentSensitivity(int gradIndex)
{
  return wrapped->getInitialTangentSensitivity(gradIndex);
}

int FrameSectionAdapter::commitSensitivity(const Vector &defSens, int gradIndex, int numGrads)
{
  return wrapped ? wrapped->commitSensitivity(defSens, gradIndex, numGrads) : -1;
}
