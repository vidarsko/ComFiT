from typing import Any, Dict, List, Optional, Tuple, Union

import numpy
import numpy as np
from numpy.typing import ArrayLike
from comfit.core.base_system import BaseSystem
import scipy as sp
from tqdm import tqdm
import matplotlib.pyplot as plt
import plotly.graph_objects as go

from comfit.plot.plot_nodes_plotly import plot_nodes_plotly

from comfit.tool.tool_colormap import tool_colormap
from comfit.tool.tool_create_orthonormal_triad import tool_create_orthonormal_triad

from comfit.nematic_liquid_crystal.plot_field_velocity_and_director_matplotlib import plot_field_velocity_and_director_matplotlib

from comfit.nematic_liquid_crystal.plot_field_velocity_and_director_plotly import plot_field_velocity_and_director_plotly



from comfit.tool.tool_math_functions import tool_levi_civita_symbol
from mpl_toolkits.mplot3d import axes3d
import matplotlib.cm as cm
from matplotlib.colors import Normalize

class NematicLiquidCrystal(BaseSystem):

    def __init__(self, dim: int, **kwargs: Any) -> None:
        """Initializes a system to simulate a (active) nematic liquid crystal

        Parameters
        ----------
        dim : int
            The dimension of the system.
        kwargs : dict, optional
            Optional keyword arguments to set additional parameters. See
            https://comfitlib.com/ClassNematicLiquidCrystal/

        Returns
        -------
        NematicLiquidCrystal
            The system object representing the nematic simulation.

        Examples
        --------
        >>> nematic = NematicLiquidCrystal(2, xRes=100, yRes = 100, alpha=-0.5)
        Creates a nematic liquid crystal with 2 dimensions and a spatial resolution of 100.
        The activity alpha is set to -0.5.
        """
        super().__init__(dim, **kwargs)

        # Type of the system
        self.Q = None
        self.Q_f = None
        self.u = None
        self.u_f = None
        self.type = 'NematicLiquidCrystal'

        #default parameters
        self.alpha = -1 if 'alpha' not in kwargs else kwargs['alpha']   #default is an extensile system
        self.K = 1 if 'K' not in kwargs else kwargs['K']
        self.A = 1 if 'A' not in kwargs else kwargs['A']
        self.B = 1 if 'B' not in kwargs else kwargs['B']
        self.C = 0 if 'C' not in kwargs  else kwargs['C']  # note: in two dim C is never called
        self.Lambda = 0 if 'Lambda' not in kwargs else kwargs['Lambda'] #flow alignment, not sure if this will be implemented
        self.gamma = 1  if 'gamma' not in kwargs else kwargs['gamma']  # rotational diffusion
        self.Gamma = 0 if 'Gamma' not in kwargs else kwargs['Gamma'] # friction,
        self.eta = 1 if 'eta' not in kwargs else kwargs['eta'] # viscosity


        for key, value in kwargs.items():
            setattr(self, key, value)

    def __str__(self) -> str:
        """Output a string representation of the system.

        Returns
        -------
        str
            A string representation of the system.
        """
        return "NematicLiquidCrystal"

    # Initial condition
    def conf_initial_condition_ordered(self, noise_strength: float = 0.01) -> None:
        """Configures the system with the nematogens pointing in the x-direction in 2D and in the z-direction in 3D
        with some random noise in the angle.

        Parameters
        ----------
        noise_strength : float
            A measure for how much noise to put in the angle

        Returns
        -------
        None
            Initialises self.Q and self.Q_f

        Raises
        ------
        Exception
            If the dimension is not 2 or 3
        """
        if self.dim == 2:
            S0 = np.sqrt(self.B)
            theta_rand = noise_strength*np.random.randn(self.xRes,self.yRes)
            self.Q = np.zeros((2,self.xRes,self.yRes))
            self.Q[0] = S0/2 *np.cos(2*theta_rand)
            self.Q[1] =  S0/2 *np.sin(2*theta_rand)


            self.Q_f = sp.fft.fft2(self.Q)

            self.k2 = self.calc_k2() # k2
            self.k2_press = self.calc_k2()
            self.k2_press[0,0] = 1 # for calculating pressure and velocity

        elif self.dim == 3:

            S0 = 1/8* self.C/self.A + 1/2 * np.sqrt(self.C**2 /(16*self.A**2) + 3*self.B)


            theta_rand = noise_strength*np.random.randn(self.xRes,self.yRes,self.zRes)
            phi_rand = noise_strength*np.random.randn(self.xRes,self.yRes,self.zRes)

            nx = np.cos(theta_rand)*np.sin(phi_rand)
            ny = np.sin(theta_rand)*np.sin(phi_rand)
            nz = np.cos(phi_rand)

            self.Q = np.zeros((5, self.xRes, self.yRes, self.zRes))
            self.Q[0] = S0 *(nx*nx -1/3)
            self.Q[1] = S0 *(nx*ny)
            self.Q[2] = S0 *(nx*nz)
            self.Q[3] = S0 *(ny*ny -1/3)
            self.Q[4] = S0 *(ny*nz)

            self.Q_f = sp.fft.fftn(self.Q, axes=(range(-self.dim, 0)))

            self.k2 = self.calc_k2()  # k2
            self.k2_press = self.calc_k2()
            self.k2_press[0, 0, 0] = 1  # for calculating pressure and velocity

        else:
            raise Exception("This dimension is not included for the moment")

    def conf_insert_disclination_dipole(
            self,
            dipole_vector: Optional[ArrayLike] = None,
            dipole_position: Optional[ArrayLike] = None
            ) -> None:
        """Sets the initial condition for a disclination dipole configuration in a 2-dimensional system.

        Returns
        -------
        None
            Configures self.Q and self.Q_f with a disclination dipole configuration.

        Raises
        ------
        Exception
            If the dimension of the system is not 2.
        """
        if not (self.dim == 2):
            raise Exception("The dimension of the system must be 2 for a disclination dipole configuration.")

        if self.Q is None:
            self.conf_initial_condition_ordered(noise_strength=0)

        if dipole_vector is None:
            dipole_vector = [self.size_x/ 3, 0]

        if dipole_position is None:
            dipole_position = self.rmid

        psi = (self.Q[0] + 1j*self.Q[1]) * np.exp(1j * self.calc_angle_field_vortex_dipole(dipole_vector, dipole_position))
        self.Q[0] = np.real(psi)
        self.Q[1] = np.imag(psi)
        self.Q_f = sp.fft.fft2(self.Q)

    def conf_initial_disclination_lines(
            self,
            position1: Optional[ArrayLike] = None,
            position2: Optional[ArrayLike] = None
            ) -> None:
        """Sets the initial condition for a disclination line in a 3-dimensional system.

        The dislocation is parallel to the z-axis

        Parameters
        ----------
        position1 : list
            the position of the first dislocation. Only the position in the xy plane is used

        Returns
        -------
        None
            Sets the value of self.Q and self.Q_f
        """
        if not (self.dim == 3):
            raise Exception("The dimension of the system must be 3 for a disclination line configuration.")

        if position1 is None:
            position1 = [self.xmid+self.size_x/3, self.ymid]
        if position2 is None:
            position2 = [self.xmid - self.size_x / 3, self.ymid]


        theta_1 = 1/2*np.arctan2((self.y-position1[1]),(self.x-position1[0]))
        theta_2 = -1/2*np.arctan2((self.y-position2[1]),(self.x-position2[0]))
        theta = theta_1 +theta_2

        S0 = 1/8* self.C/self.A + 1/2 * np.sqrt(self.C**2 /(16*self.A**2) + 3*self.B)

        nx =  np.cos(theta)
        ny = np.sin(theta)
        nz = np.zeros_like(nx)

        self.Q = np.zeros((5, self.xRes, self.yRes, self.zRes))
        self.Q[0] = S0 * (nx * nx - 1 / 3)
        self.Q[1] = S0 * (nx * ny)
        self.Q[2] = S0 * (nx * nz)
        self.Q[3] = S0 * (ny * ny - 1 / 3)
        self.Q[4] = S0 * (ny * nz)

        self.Q_f = sp.fft.fftn(self.Q, axes=(range(-self.dim, 0)))

        self.k2 = self.calc_k2()  # k2
        self.k2_press = self.calc_k2()
        self.k2_press[0, 0, 0] = 1




    def conf_active_channel(self, width: Optional[float] = None, interface_width: float = 7) -> None:
        """Configures the activity to zero everywhere except for inside a channel of width "width"

        Parameters
        ----------
        width : float
            width of the channel
        interface_width : float, optional
            width of interface

        Returns
        -------
        None
            Updates the activity to the channel configuration.
        """
        if self.dim ==2:
            X, Y = np.meshgrid(self.x, self.y, indexing='ij')
            alpha_0 = self.alpha
            if width is None:
                width = self.size_x/3

            self.alpha = alpha_0*(1- 1 / 2 * (2 + np.tanh((X - self.xmid - width/2) / interface_width) - np.tanh((X - self.xmid + width/2) / interface_width)))
        else:
            raise Exception("The active channel is only permitted in two dimensions")

    ## calculations related to the flow field
    def conf_velocity(self, Q: np.ndarray) -> None:
        '''
        Updates the velocity and its fourier transform given a nematic field Q.

        Parameters
        ----------
        Q : numpy.ndarray
            the Q tensor

        Returns
        -------
        None
            Updates self.u and self.u_f.
        '''
        F_af = self.calc_active_force_f(Q)
        F_pf = self.calc_passive_force_f(Q)
        p_f = self.calc_pressure_f(F_af,F_pf)
        grad_pf = self.calc_gradient_pressure_f(p_f)
        self.u_f = (F_af + F_pf-grad_pf )/ (self.Gamma +self.eta*self.k2_press)

        self.u = np.real(sp.fft.ifftn(self.u_f, axes=(range(-self.dim, 0))))

    def calc_active_force_f(self, Q: np.ndarray) -> np.ndarray:
        '''Function that calculates the active force in Fourier space.

        Parameters
        ----------
        Q : numpy.ndarray
            the order parameter that we use to find the force.

        Returns
        -------
        numpy.ndarray
            The active force in Fourier space
        '''
        F_af = []
        for j in range(self.dim):
            F_af.append(sum(1j*self.k[i]*sp.fft.fftn(self.alpha *self.get_component_from_symmetric_traceless_tensor(Q,j,i),axes=(range(-self.dim, 0)) ) for i in range(self.dim)))
        return np.array(F_af)

    def calc_passive_force_f(self, Q: np.ndarray) -> np.ndarray:
        '''Calculates the passive force in Fourier space

        Parameters
        ----------
        Q : numpy.ndarray
            the order parameter that we use to find the force.

        Returns
        -------
        numpy.ndarray
            The passive force in Fourier space
        '''
        Pi_f = self.calc_passive_stress_f(Q)
        F_pf = []
        for j in range(self.dim):
            F_pf.append(sum(1j * self.k[i] *Pi_f[j][i] for i in range(self.dim)))
        return numpy.array(F_pf)

    def calc_passive_stress_f(self, Q: np.ndarray) -> np.ndarray:
        """Calculates the passive stress in Fourier space

        Parameters
        ----------
        Q : numpy.ndarray
            the order parameter that we use to find the stress.

        Returns
        -------
        numpy.ndarray
            The passive stress in Fourier space
        """
        if self.dim == 2:
            H = self.calc_molecular_field(Q)
            Antisym_QH = np.zeros((1, self.xRes, self.yRes), dtype=np.complex128)
            Antisym_QH[0] = sum(self.get_component_from_symmetric_traceless_tensor(Q,0,k)*self.get_component_from_symmetric_traceless_tensor(H,k,1) -self.get_component_from_symmetric_traceless_tensor(H,0,k)*self.get_component_from_symmetric_traceless_tensor(Q,k,1) for k in range(self.dim))
            Ericksen = np.zeros((self.dim,self.xRes,self.yRes),dtype=np.complex128)
            Ericksen[0] = - self.K*sum(sp.fft.ifftn(1j*self.k[0]*sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q,m,l)))*
                                              sp.fft.ifftn(1j * self.k[0] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q,m,l)))
                                              for m in range(self.dim) for l in range(self.dim))
            Ericksen[1] = - self.K*sum(sp.fft.ifftn(1j*self.k[0]*sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q,m,l)))*
                                              sp.fft.ifftn(1j * self.k[1] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q,m,l)))
                                              for m in range(self.dim) for l in range(self.dim))

            stress = np.zeros((self.dim,self.dim,self.xRes,self.yRes),dtype=np.complex128)
            for i in range(self.dim):
                for j in range(self.dim):
                    stress[i][j] = self.get_component_from_symmetric_traceless_tensor(Ericksen,i,j) + self.get_component_from_antisymmetric_tensor(Antisym_QH,i,j)
            return sp.fft.fftn(stress, axes=(range(-self.dim, 0)) )

        elif self.dim == 3:

            H = self.calc_molecular_field(Q)

            Antisym_QH = np.zeros((3, self.xRes, self.yRes,self.zRes), dtype=np.complex128)

            Antisym_QH[0] = sum(self.get_component_from_symmetric_traceless_tensor(Q,0,k)*self.get_component_from_symmetric_traceless_tensor(H,k,1) -self.get_component_from_symmetric_traceless_tensor(H,0,k)*self.get_component_from_symmetric_traceless_tensor(Q,k,1) for k in range(self.dim))
            Antisym_QH[1] = sum(
                self.get_component_from_symmetric_traceless_tensor(Q, 0, k) * self.get_component_from_symmetric_traceless_tensor(H, k, 2) - self.get_component_from_symmetric_traceless_tensor(H, 0, k) * self.get_component_from_symmetric_traceless_tensor(Q, k, 2) for k in
                range(self.dim))
            Antisym_QH[2] = sum(
                self.get_component_from_symmetric_traceless_tensor(Q, 1, k) * self.get_component_from_symmetric_traceless_tensor(H, k, 2) - self.get_component_from_symmetric_traceless_tensor(H, 1, k) * self.get_component_from_symmetric_traceless_tensor(Q, k, 2) for k in
                range(self.dim))

            Ericksen = np.zeros((5, self.xRes, self.yRes,self.zRes), dtype=np.complex128)
            Ericksen[0] = - self.K * sum(sp.fft.ifftn(1j * self.k[0] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l))) *
                                            sp.fft.ifftn(1j * self.k[0] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l)))
                                            for m in range(self.dim) for l in range(self.dim))
            Ericksen[1] = - self.K * sum(sp.fft.ifftn(1j * self.k[0] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l))) *
                                            sp.fft.ifftn(1j * self.k[1] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l)))
                                            for m in range(self.dim) for l in range(self.dim))
            Ericksen[2] = - self.K * sum(sp.fft.ifftn(1j * self.k[0] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l))) *
                                            sp.fft.ifftn(1j * self.k[2] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l)))
                                            for m in range(self.dim) for l in range(self.dim))
            Ericksen[3] = - self.K * sum(sp.fft.ifftn(1j * self.k[1] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l))) *
                                            sp.fft.ifftn(1j * self.k[1] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l)))
                                            for m in range(self.dim) for l in range(self.dim))
            Ericksen[4] = - self.K * sum(sp.fft.ifftn(1j * self.k[1] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l))) *
                                            sp.fft.ifftn(1j * self.k[2] * sp.fft.fftn(self.get_component_from_symmetric_traceless_tensor(Q, m, l)))
                                            for m in range(self.dim) for l in range(self.dim))

            stress = np.zeros((self.dim,self.dim,self.xRes,self.yRes,self.zRes))
            for i in range(self.dim):
                for j in range(self.dim):
                    stress[i][j] = self.get_component_from_symmetric_traceless_tensor(Ericksen,i,j) + self.get_component_from_antisymmetric_tensor(Antisym_QH,i,j)
            return sp.fft.fftn(stress, axes=(range(-self.dim, 0)) )

    def calc_trace_Q2(self, Q: np.ndarray) -> np.ndarray:

        if self.dim == 2:
            return 2*( Q[0]**2 + Q[1]**2)
        elif self.dim == 3:
            return 2 *(Q[0]**2 + Q[1]**2+ Q[2]**2+Q[3]**2 + Q[4]**2 + Q[0]*Q[3])


    def calc_molecular_field(self, Q: np.ndarray) -> np.ndarray:
        """Finds the molecular field

        Parameters
        ----------
        Q : numpy.ndarray
            The nematic tensor

        Returns
        -------
        numpy.ndarray
            The molecular field
        """

        Q2 =  self.calc_trace_Q2(Q)
        temp = -self.K * sp.fft.ifftn( self.k2* sp.fft.fftn(Q,axes=(range(-self.dim,0))),axes=(range(-self.dim,0)) )

        if self.dim == 2 or self.C == 0:
            return temp +self.A*self.B*Q -2*self.A*Q2*Q

        elif self.dim == 3:
            C_term = np.zeros((5,self.xRes,self.yRes,self.zRes))

            C_term[0] = self.C * (Q[0]**2 + Q[1]**2 +Q[2]**2 - 1/3 *Q2)
            C_term[1] = self.C * (Q[0]*Q[1] + Q[1]*Q[3] +Q[2]*Q[4])
            C_term[2] = self.C * (Q[1]*Q[4] -Q[2] * Q[3] )
            C_term[3] = self.C * (Q[1]**2 + Q[3]**2 +Q[4]**2 - 1/3 *Q2)
            C_term[4] = self.C * (Q[1]*Q[2]  -Q[4]*Q[0] )

            return temp +self.A*self.B*Q -2*self.A*Q2*Q +C_term


    def calc_pressure_f(self, F_af: np.ndarray, F_pf: np.ndarray) -> np.ndarray:
        '''Calculates the pressure in Fourier space. The zero mode is set to zero

        Parameters
        ----------
        F_af : numpy.ndarray
            the active force in Fourier space
        F_pf : numpy.ndarray
            the passive force in Fourier space

        Returns
        -------
        numpy.ndarray
            The pressure
        '''
        p_af = sum(1j*self.k[i]*F_af[i] for i in range(self.dim))
        p_pf = sum(1j*self.k[i]*F_pf[i] for i in range(self.dim))
        return -(p_af + p_pf)/self.k2_press

    
    def calc_gradient_pressure_f(self, p_f: np.ndarray) -> np.ndarray:
        """Calculates the gradient of the pressure

        Parameters
        ----------
        p_f : numpy.ndarray
            the pressure in Fourier space

        Returns
        -------
        numpy.ndarray
            Gradient of the pressure
        """
        grad_pf = []
        for i in range(self.dim):
            grad_pf.append(1j*self.k[i]*p_f)
        return np.array(grad_pf)

    def calc_vorticity_tensor(self) -> np.ndarray:
        """Calculates the vorticity tensor

        Returns
        -------
        numpy.ndarray
            The vorticity tensor
        """
        if self.dim == 2:

            Omega_f = (1j*self.k[0]*self.u_f[1] -1j*self.k[1]*self.u_f[0])/2
            Omega = sp.fft.ifftn(Omega_f,axes=range(-self.dim,0))
            return np.real(Omega)

        elif self.dim ==3:
            Omega = np.zeros((3,self.xRes,self.yRes,self.zRes))
            Omega[0] = np.real(sp.fft.ifftn((1j*self.k[0]*self.u_f[1] -1j*self.k[1]*self.u_f[0])/2,axes=range(-self.dim,0)))
            Omega[1] = np.real(sp.fft.ifftn((1j * self.k[0] * self.u_f[2] - 1j * self.k[2] * self.u_f[0]) / 2,
                                            axes=range(-self.dim, 0)))
            Omega[2] = np.real(sp.fft.ifftn((1j * self.k[1] * self.u_f[2] - 1j * self.k[2] * self.u_f[1]) / 2,
                                            axes=range(-self.dim, 0)))
            return Omega

    def calc_strain_rate_tensor_f(self) -> np.ndarray:
        """
        Calculates the strainrate tensor

        Returns
        -------
        numpy.ndarray
            The strainrate
        """
        trace_u = sum(1j*self.k[i]*self.u_f[i] for i in range(self.dim))
        if self.dim == 2:
            E_f = np.zeros((2,self.xRes,self.yRes),dtype=np.complex128)
            E_f[0] = (1j*self.k[0] *self.u_f[0]) - trace_u/2
            E_f[1] = (1j*self.k[0] *self.u_f[1] +1j*self.k[1] *self.u_f[0])/2
        elif self.dim == 3:
            E_f = np.zeros((5, self.xRes, self.yRes,self.zRes), dtype=np.complex128)
            E_f[0] = (1j*self.k[0] *self.u_f[0]) - trace_u/3
            E_f[1] = (1j*self.k[0] *self.u_f[1] +1j*self.k[1] *self.u_f[0])/2
            E_f[2] = (1j * self.k[0] * self.u_f[2] + 1j * self.k[2] * self.u_f[0]) / 2
            E_f[3] =  (1j*self.k[1] *self.u_f[1]) - trace_u/3
            E_f[4] = (1j * self.k[1] * self.u_f[2] + 1j * self.k[2] * self.u_f[1]) / 2
        return E_f

    ## Calculation of non-linear evolution terms
    def calc_nonlinear_evolution_function_f(self, Q: np.ndarray, t: float) -> np.ndarray:
        """Calculates the non-linear evolution function for the nematic

        Parameters
        ----------
        Q : numpy.ndarray
            the nematic order parameter

        Returns
        -------
        numpy.ndarray
            The non-linear evolution function evaluated in Fourier space
        """
        if self.dim == 2:
            self.conf_velocity(Q)
            Q_f = sp.fft.fftn(Q,axes=range(-self.dim,0))
            N_f = self.calc_nonlinear_evolution_term_no_flow_f(Q,t)
            Omega =self.calc_vorticity_tensor()
            Antisym_Omega_Q = np.zeros_like(Q_f)

            Antisym_Omega_Q[0] = -2 *Q[1]*Omega
            Antisym_Omega_Q[1] = 2*Q[0]*Omega

            advectiv_deriv = - sum(self.u[k]* sp.fft.ifftn(1j*self.k[k] * Q_f,axes=(range(-self.dim,0)))for k in range(self.dim) )

            return sp.fft.fftn(Antisym_Omega_Q +advectiv_deriv, axes=range(-self.dim,0)) +N_f

        elif self.dim == 3:
            self.conf_velocity(Q)
            Q_f = sp.fft.fftn(Q, axes=range(-self.dim, 0))
            N_f = self.calc_nonlinear_evolution_term_no_flow_f(Q,t)
            Omega = self.calc_vorticity_tensor()

            advectiv_deriv = - sum(
                self.u[k] * sp.fft.ifftn(1j * self.k[k] * Q_f, axes=(range(-self.dim, 0))) for k in range(self.dim))

            Antisym_Omega_Q = np.zeros_like(Q_f)

            Antisym_Omega_Q[0] = -2 * (Q[1]*Omega[0] + Q[2]*Omega[1] )
            Antisym_Omega_Q[1] = Omega[0]*(Q[0]-Q[3]) - Omega[2]*Q[2] -Omega[1]*Q[4]
            Antisym_Omega_Q[2] = Omega[1]*(2*Q[0] + Q[3] ) + Omega[2]*Q[1] - Omega[0]*Q[4]
            Antisym_Omega_Q[3] = 2*(Q[1]*Omega[0] -Q[4]*Omega[2])
            Antisym_Omega_Q[4] = Omega[2]*(2*Q[3]+Q[0]) + Omega[1]*Q[1] + Omega[0]*Q[2]

            return sp.fft.fftn(Antisym_Omega_Q + advectiv_deriv, axes=range(-self.dim, 0)) + N_f

        else:
            raise Exception("This dimension is not implemented at the moment")

    def calc_nonlinear_evolution_term_no_flow_f(self, Q: np.ndarray, t: float) -> np.ndarray:
        """Calculates the non-linear evolution function for the nematic without the flow field

        Parameters
        ----------
        Q : numpy.ndarray
            the nematic order parameter

        Returns
        -------
        numpy.ndarray
            The non-linear evolution function evaluated in Fourier space
        """
        Q2 = self.calc_trace_Q2(Q)
        if self.dim ==2 or self.C == 0:
            return -2*self.A*sp.fft.fftn(Q2 *Q,axes =(range(-self.dim,0)))/self.gamma

        elif self.dim == 3:
            C_term = np.zeros((5, self.xRes, self.yRes, self.zRes))

            C_term[0] = self.C * (Q[0] ** 2 + Q[1] ** 2 + Q[2] ** 2 - 1 / 3 * Q2)
            C_term[1] = self.C * (Q[0] * Q[1] + Q[1] * Q[3] + Q[2] * Q[4])
            C_term[2] = self.C * (Q[1] * Q[4] - Q[2] * Q[3])
            C_term[3] = self.C * (Q[1] ** 2 + Q[3] ** 2 + Q[4] ** 2 - 1 / 3 * Q2)
            C_term[4] = self.C * (Q[1] * Q[2] - Q[4] * Q[0])
            return -2*self.A*sp.fft.fftn(Q2 *Q,axes =(range(-self.dim,0)))/self.gamma + sp.fft.fftn(C_term ,axes =(range(-self.dim,0)))/self.gamma


##### evolvers
    def evolve_nematic(self, number_of_steps: int, method: str = 'ETD2RK') -> None:
        '''Evolves the nematic system

        Parameters
        ----------
        number_of_steps : int
            the number of time steps that we are evolving the equation
        method : string
            the integration method we want to use. ETD2RK is sett as default

        Returns
        -------
        None
            Updates the fields self.Q and self.Q_f
        '''
        omega_f = (self.A * self.B - self.K * self.k2) / self.gamma

        if method == 'ETD2RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD2RK(omega_f)
            solver = self.evolve_ETD2RK_loop

        elif method == 'ETD4RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD4RK(omega_f)
            solver = self.evolve_ETD4RK_loop
        else:
            raise Exception('Mehtod is not implemented')
        for n in tqdm(range(number_of_steps), desc='evolving the active nematic'):
            self.Q, self.Q_f = solver(integrating_factors_f,
                                                       self.calc_nonlinear_evolution_function_f,
                                                       self.Q, self.Q_f)
        self.Q = np.real(self.Q)
        self.conf_velocity(self.Q)

    def evolve_nematic_no_flow(self, number_of_steps: int, method: str = 'ETD2RK') -> None:
        ''' Evolves the nematic system without the flow field

        Parameters
        ----------
        number_of_steps : int
            the number of time steps that we are evolving the equation
        method : string
            the integration method we want to use. ETD2RK is sett as default

        Returns
        -------
        None
            Updates the fields self.Q and self.Q_f
        '''
        omega_f = (self.A * self.B - self.K * self.k2) / self.gamma

        if method == 'ETD2RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD2RK(omega_f)
            solver = self.evolve_ETD2RK_loop

        elif method == 'ETD4RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD4RK(omega_f)
            solver = self.evolve_ETD4RK_loop
        else:
            raise Exception('Mehtod is not implemented')

        for n in tqdm(range(number_of_steps), desc='evolving the active nematic'):
            self.Q, self.Q_f = solver(integrating_factors_f,self.calc_nonlinear_evolution_term_no_flow_f,
                                                           self.Q, self.Q_f)
        self.Q = np.real(self.Q)


    ## Disclination tracking
    def calc_disclination_density(self) -> np.ndarray:
        """
        Calculates the disclination density for the nematic. Note that in three dimension the disclination density is a tensor

        Returns
        -------
        numpy.ndarray
            The disclination density
        """
        if self.dim == 2:
            psi0 = np.sqrt(self.B)/2
            psi =[self.Q[0],self.Q[1]]
            return self.calc_defect_density(psi, psi0)

        elif self.dim == 3:
            # Precompute the real-space gradients of every independent tensor
            # component once (dim batched iffts) instead of recomputing the
            # same ifftn calls repeatedly inside the sums below.
            Q_gradient = [np.real(self.ifft(1j*self.k[m]*self.Q_f)) for m in range(self.dim)]

            def d(m: int, n: int, a: int) -> np.ndarray:
                return self.get_component_from_symmetric_traceless_tensor(Q_gradient[m], n, a)

            D = np.zeros((self.dim,self.dim,self.xRes,self.yRes,self.zRes))
            term_trace = sum(d(k,k,a)*d(l,l,a) - d(k,l,a)*d(l,k,a)
                                    for k in range(self.dim) for a in range(self.dim) for l in range(self.dim))

            for gam in range(self.dim):
                for i in range(self.dim):
                    D[gam, i] = 2*sum(d(gam,k,a)*d(k,i,a) - d(gam,i,a)*d(k,k,a)
                                    for k in range(self.dim) for a in range(self.dim))
                    if gam == i:
                        D[gam,i] += term_trace
            S0 = self.calc_equilibrium_S()
            return D/(S0**2 *np.pi)
        else:
            raise Exception("Only two and three dimensions are currently supported")


    def calc_disclination_density_decoupled(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Calculates the decoupled disclination density in three dimensions.

        Returns
        -------
        omega : numpy.ndarray
            The scalar magnitude of the disclination density tensor.
        rotation_field : numpy.ndarray
            The rotation vector field, the leading eigenvector of the disclination density tensor
            contracted with its transpose.
        T : numpy.ndarray
            The tangent vector, the leading eigenvector of the disclination density tensor's
            transpose contracted with itself.
        rho_trace : numpy.ndarray
            The trace of the disclination density tensor.
        """
        if self.dim == 3:
            rho = self.calc_disclination_density()


            omega = np.sqrt(sum(rho[i,j]*rho[i,j] for i in range(self.dim) for j in range(self.dim)) )

            DDT = np.zeros((self.xRes,self.yRes,self.zRes,self.dim,self.dim))
            DTD = np.zeros((self.xRes,self.yRes,self.zRes,self.dim,self.dim))

            for i in range(self.dim):
                for j in range(self.dim):
                    DDT[:,:,:,i,j] = sum(rho[i,k]*rho[j,k] for k in range(self.dim))
                    DTD[:, :, :, i, j] = sum(rho[k,i] * rho[ k,j] for k in range(self.dim))

            vals_1,vecs_1 =  numpy.linalg.eigh(DDT)
            vals_2, vecs_2 = numpy.linalg.eigh(DTD)

            rotation_field = np.transpose(vecs_1[:,:,:,:,2], (3,0,1,2))
            T = np.transpose(vecs_2[:,:,:,:,2], (3,0,1,2))
            rho_trace = sum(rho[i,i] for i in range(self.dim))
            return omega, rotation_field, T, rho_trace

    def calc_g_matrix(self, dt_Q: np.ndarray) -> np.ndarray:
        """Calculates the matrix g, that is used to find the disclination velocity in 3D

                Returns
                -------
                numpy.ndarray
                    The g matrix
                """
        if not self.dim == 3:
            raise Exception("The g matrix is only relevant in 3D")
        g =  np.zeros((self.dim,self.dim,self.xRes,self.yRes,self.zRes))
        for gamma in range(self.dim):
            for k in range(self.dim):
                g[gamma,k] = sum(tool_levi_civita_symbol(gamma,mu,nu) * self.get_component_from_symmetric_traceless_tensor(dt_Q,mu,alpha)
                       * np.real(sp.fft.ifftn(1j*self.k[k]* self.get_component_from_symmetric_traceless_tensor(self.Q_f,nu,alpha)))
                       for mu in range(self.dim) for nu in range(self.dim) for alpha in range(self.dim))
        return g


    def calc_dt_psi(self, Q_prev: np.ndarray, delta_t: float) -> np.ndarray:
        """Calculates the time derivative of the order parameter as a complex field

        Parameters
        ----------
        Q_prev : numpy.ndarray
            the order parameter at the previous time step
        delta_t : float
            the time step

        Returns
        -------
        numpy.ndarray
            The time derivative of the order parameter
        """

        dt_Q = (self.Q -Q_prev)/delta_t
        return dt_Q[0] + 1j*dt_Q[1]

    def calc_equilibrium_S(self) -> Union[float, np.ndarray]:
        '''Calculates the strength of nematic order S

        Returns
        -------
        numpy.ndarray
            equilibrium value of S
        '''
        if self.dim == 2:
            return  np.sqrt(self.B)

        elif self.dim == 3:
            S0 = 1 / 8 * self.C / self.A + 1 / 2 * np.sqrt(self.C ** 2 / (16 * self.A ** 2) + 3 * self.B)
            return S0

    def calc_order_and_director(self) -> Tuple[np.ndarray, Union[List[np.ndarray], np.ndarray]]:
        """Calculates the amount of order (S) and the director field (n)

        Returns
        -------
        tuple
            Tuple consisting of
                - Amount of order (scalar field)
                - the director field (vector field)
        """
        if self.dim == 2:
            psi_n = self.Q[0] + 1j*self.Q[1]
            angle = np.angle(psi_n)
            S =2 * np.sqrt((self.Q[0]) ** 2 + (self.Q[1]) ** 2)
            return S, [np.cos(angle/2),np.sin(angle/2)]
        elif self.dim ==3:
        ## need to construct a matrix
            Q_eig = numpy.zeros((self.xRes,self.yRes,self.zRes,self.dim,self.dim))
            for i in range(self.dim):
                for j in range(self.dim):
                    Q_eig[:,:,:,i,j] = self.get_component_from_symmetric_traceless_tensor(self.Q,i,j)

            eigvals, eigvectors = numpy.linalg.eigh(Q_eig)
            S = 3/2 *eigvals[:,:,:,2]
            n = np.transpose(eigvectors[:,:,:,:,2], (3,0,1,2))

            return S, n

    def calc_disclination_velocity_field(
            self,
            dt_Q: np.ndarray,
            tangent_vector: Optional[np.ndarray] = None,
            rotation_vector: Optional[np.ndarray] = None,
            g_matrix: Optional[np.ndarray] = None,
            disclination_density_magnitude: Optional[Union[float, np.ndarray]] = None
            ) -> Union[List[np.ndarray], np.ndarray]:
        """
        Calculates the velocity field of the disclination in two dimensions

        Parameters
        ----------
        dt_Q : numpy.ndarray
            the time derivative of the order parameter
        tangent_vector : numpy.ndarray, optional
            the unit tangent vector to the disclination line (3D only)
        rotation_vector : numpy.ndarray, optional
            the unit rotation vector of the disclination line, i.e. the axis about which the
            director winds (3D only)
        g_matrix : numpy.ndarray, optional
            the auxiliary tensor coupling `dt_Q` to the spatial derivatives of `self.Q`, from
            `calc_g_matrix` (3D only)
        disclination_density_magnitude : numpy.ndarray, optional
            the scalar magnitude of the disclination density tensor (3D only)

        Returns
        -------
        numpy.ndarray
            The velocity field.
            Note in 2D this returns a field while in 3D this is returning a vector
        """
        if self.dim ==2:

            psi = self.Q[0] +1j*self.Q[1]

            dt_psi = dt_Q[0] + 1j * dt_Q[1]

            return self.calc_defect_velocity_field([np.real(psi), np.imag(psi)],
                                                   [np.real(dt_psi), np.imag(dt_psi)])
        if self.dim ==3:
            if (tangent_vector is not None) and (rotation_vector is not None) and (g_matrix is not None) and (disclination_density_magnitude is not None):
                dot_Omega_g = np.zeros((self.dim))
                for i in range(self.dim):
                    dot_Omega_g[i] = sum(rotation_vector[k] * g_matrix[k,i] for k in range(self.dim))

                dislocation_velocity = np.zeros((self.dim))
                for i in range(self.dim):
                    dislocation_velocity[i] = sum(
                        tool_levi_civita_symbol(i,j,k)*tangent_vector[j]* dot_Omega_g[k] for j in range(self.dim)
                        for k in range(self.dim)
                    )
                # calc_disclination_density normalizes the tensor by pi*S0**2, which the
                # velocity law does not, so that normalization is undone here.
                normalization = np.pi*self.calc_equilibrium_S()**2
                return 2*dislocation_velocity/(normalization*disclination_density_magnitude)


    def calc_disclination_polarization_field(self) -> np.ndarray:
        """Calculates the polarization field of the disclination in two dimensions

        Returns
        -------
        numpy.ndarray
            The polarization field
        """
        ex = np.real(sp.fft.ifftn(1j*self.k[0]*self.Q_f[0] + 1j*self.k[1]*self.Q_f[1]))
        ey = np.real(sp.fft.ifftn(1j * self.k[0] * self.Q_f[1] - 1j * self.k[1] * self.Q_f[0]))
        return np.array([ex,ey])

    def calc_disclination_nodes(
            self,
            dt_Q: Optional[np.ndarray] = None,
            polarization: Optional[np.ndarray] = None,
            charge_tolerance: float = 0.1
            ) -> List[Dict[str, Any]]:
        """Calculates the positions and charges of disclination nodes based on the disclination density.

        Parameters
        ----------
        dt_Q : numpy.ndarray, optional
            The time derivative of the order parameter. If not provided, the velocity of the disclination nodes will not be calculated.
        polarization : numpy.ndarray, optional
            The polarization field for positive defects in 2D. If provided the direction of the positive defects are shown.
        charge_tolerance : float, optional
            The tolerance given to the defect finding algorithm in 3D. Default 0.1

        Returns
        -------
        list of dict
            A list of dictionaries representing the disclination nodes. Each dictionary contains the following keys:
                  - 'position_index': The position index of the disclination node in the disclination density array.
                  - 'charge': The charge of the disclination node.
                  - 'position': The position of the disclination node as a list [x, y].
                  - 'velocity': The velocity of the disclination node as a list [vx, vy].
            In 3F the charge key is removed and we instead have
                  -'tangent_vector': The tangent vector of the dislocation
                  -'rotation_vector': The rotation vector of the dislocation
        """

        # Calculate disclination density
        if self.dim == 2:

            rho = self.calc_disclination_density()

            if dt_Q is not None:
                velocity_field = self.calc_disclination_velocity_field(dt_Q)


            disclination_nodes = self.calc_defect_nodes(np.abs(rho))
            for disclination in disclination_nodes:
                disclination['charge'] = np.sign(rho[disclination['position_index']])

                if dt_Q is not None:
                    disclination['velocity'] = [velocity_field[0][disclination['position_index']],
                                          velocity_field[1][disclination['position_index']]]
                else:
                    disclination['velocity'] = [float('nan'), float('nan')]

                if disclination['charge'] >0 and polarization is not None:
                    disclination['polarization'] = [polarization[0][disclination['position_index']]
                        ,polarization[1][disclination['position_index']]]
                else:
                    disclination['polarization'] = [float('nan'), float('nan')]

        elif self.dim == 3:
            omega, rotation_field, T, rho_trace = self.calc_disclination_density_decoupled()
            disclination_nodes = self.calc_defect_nodes(omega,charge_tolerance=charge_tolerance)
            position_list = []
            if dt_Q is not None:
                g_matrix = self.calc_g_matrix(dt_Q)

            for disclination in disclination_nodes:

                tangent_vector = np.array([T[i][disclination['position_index']] for i in range(3)])
                rotation_vector = np.array([rotation_field[i][disclination['position_index']] for i in range(3)])
                omega_at_dislocation = omega[disclination['position_index']]


                for i in range(len(position_list)):
                    pos = position_list[i]
                    if np.sqrt(sum( (disclination['position'][i] -pos[i])**2 for i in range(self.dim) )) <  5*self.a0:
                        tan_neight = disclination_nodes[i]['tangent_vector']
                        if sum((tan_neight[j] -tangent_vector[j] )**2 -(tan_neight[j] + tangent_vector[j])**2 for j in range(self.dim)) > 0:

                            tangent_vector = -1* tangent_vector
                        break

                if np.sign(np.sum([tangent_vector[i]*rotation_vector[i] for i in range(self.dim)])) != np.sign(rho_trace[disclination['position_index']]):
                    rotation_vector = -1*rotation_vector

                if dt_Q is not None:
                    g = np.zeros((self.dim,self.dim))
                    for i in range(self.dim):
                        for j in range(self.dim):
                            g[i,j] = g_matrix[i,j][disclination['position_index']]

                    disclination_velocity = self.calc_disclination_velocity_field(dt_Q,tangent_vector=tangent_vector, rotation_vector=rotation_vector, g_matrix=g,disclination_density_magnitude=omega_at_dislocation)
                    disclination['velocity'] = disclination_velocity

                disclination['tangent_vector'] = tangent_vector
                disclination['rotation_vector'] = rotation_vector

                position_list.append(disclination['position'])

        return disclination_nodes

    def plot_field_velocity_and_director(
            self,
            field: np.ndarray,
            velocity: Union[List[np.ndarray], np.ndarray],
            director: Union[List[np.ndarray], np.ndarray],
            **kwargs: Any
            ) -> Tuple[Union[go.Figure, plt.Figure], Any]:
        """Plot a field together with a velocity field and a director field in 2 dimensions.

        The velocity is shown as streamlines and the director as line segments.

        Parameters
        ----------
        field : np.ndarray
            The field to be plotted.
        velocity : list or np.ndarray
            The velocity to be plotted, for instance self.u.
        director : list or np.ndarray
            The director to be plotted, as given by calc_order_and_director.
        kwargs : Any
            Keyword arguments for the plot, the same as for plot_field.
            See https://comfitlib.com/Plotting/ for a full list of keyword arguments.
            In addition, spacing is the number of grid points between the line segments.

        Returns
        -------
        Tuple[Union[go.Figure, plt.Figure], Any]
            Tuple containing the figure (plotly or matplotlib) and the axes
            dictionary (plotly or matplotlib).
        """
        plot_lib = kwargs.get('plot_lib', self.plot_lib)

        if plot_lib == 'plotly':
            return plot_field_velocity_and_director_plotly(self, field, velocity, director, **kwargs)
        elif plot_lib == 'matplotlib':
            return plot_field_velocity_and_director_matplotlib(self, field, velocity, director, **kwargs)
