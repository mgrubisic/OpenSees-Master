try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
from math import sqrt
import re
import pytest

# The critical time step reported by ExplicitBathe is 2/omega_max of the
# undamped element with a row-sum lumped mass, compared here with closed forms.

def reported(dt,capfd):
   """Run one step and return the reported undamped dt_crit and the output."""
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('Diagonal')
   ops.algorithm('Linear')
   ops.integrator('ExplicitBathe',0.54,1)
   ops.analysis('Transient','-noWarnings')
   capfd.readouterr()
   assert ops.analyze(1,dt) == 0
   err = capfd.readouterr().err
   return float(re.search(r'UNDAMPED: dt_crit = (\S+)',err).group(1)), err

def trusses(lengths,rho,*options):
   ops.wipe()
   ops.model('basic','-ndm',1,'-ndf',1)
   ops.uniaxialMaterial('Elastic',1,1000.0)
   ops.node(0,0.0)
   ops.fix(0,1)
   x = 0.0
   for tag,L in enumerate(lengths,1):
      x += L
      ops.node(tag,x)
      ops.element('Truss',tag,tag-1,tag,2.0,1,'-rho',rho,*options)

# EA = 2000 and rho = 5 per unit length: omega_max = 2c/L with c = 20, so
# dt_crit = L/c. Truss returns its mass and stiffness in the same matrix.
@pytest.mark.parametrize('options',[(),('-cMass',1)])
def test_truss(options,capfd):
   trusses([1.0],5.0,*options)
   dt_crit, err = reported(0.01,capfd)
   assert dt_crit == pytest.approx(1.0/20.0,rel=1e-5)
   assert '[OK]' in err

def test_shortest_truss_governs(capfd):
   trusses([1.0,0.4,2.0],5.0)
   dt_crit, err = reported(0.01,capfd)
   assert dt_crit == pytest.approx(0.4/20.0,rel=1e-5)
   assert '@ element #2' in err

def test_step_above_critical_is_reported(capfd):
   trusses([1.0],5.0)
   dt_crit, err = reported(0.06,capfd)
   assert 'dt > dt_crit' in err
   assert '[OK]' not in err

def test_brick(capfd):
   # the highest mode of a unit cube is uniform expansion:
   # omega_max^2 = 12 K/rho, with K the bulk modulus
   E, nu, rho = 1000.0, 0.25, 2.0
   ops.wipe()
   ops.model('basic','-ndm',3,'-ndf',3)
   corners = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
   for tag,(x,y,z) in enumerate(corners,1):
      ops.node(tag,float(x),float(y),float(z))
   ops.nDMaterial('ElasticIsotropic',1,E,nu,rho)
   ops.element('stdBrick',1,*range(1,9),1)

   dt_crit, err = reported(0.001,capfd)
   K = E/(3.0*(1.0 - 2.0*nu))
   assert dt_crit == pytest.approx(2.0/sqrt(12.0*K/rho),rel=1e-5)

def test_nodal_mass_only_is_not_reported_as_stable(capfd):
   trusses([1.0],0.0)
   ops.mass(1,5.0)
   dt_crit, err = reported(0.01,capfd)
   assert 'critical timestep is unknown' in err
   assert '[OK]' not in err
