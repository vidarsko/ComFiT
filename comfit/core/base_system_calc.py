from math import factorial
from typing import Literal, Optional, Union, Any, Callable

import numpy as np
from numpy.typing import ArrayLike
import scipy as sp

from comfit.tool.tool_math_functions import tool_multinom

class BaseSystemCalc:
    """Calculation method for the base system class"""
    # CALCULATION FUNCTIONS

    # Calculation of angle fields for vortices of different types
    def calc_angle_field_single_vortex(
        self,
        position: Optional[ArrayLike] = None,
        charge: float = 1
    ) -> np.ndarray:
        """Calculate the angle field due to a single vortex.
        
        Parameters
        ----------
        position : array_like, optional
            The position of the vortex. Defaults to None.
        charge : float, optional
            The charge of the vortex. Defaults to 1.
        
        Returns
        -------
        numpy.ndarray
            The angle field calculated for the vortex.
            
        Raises
        ------
        Exception
            If the dimension of the system is not 2.
        """
        if self.dim != 2:
            raise Exception("The dimension of the system must be 2 for a single point vortex.")

        if position is None:
            position = [self.xmid, self.ymid]
        
        theta = charge * np.arctan2(self.y - position[1], self.x - position[0])

        return np.mod(theta + np.pi, 2 * np.pi) - np.pi

    def calc_angle_field_vortex_dipole(
        self,
        dipole_vector: Optional[ArrayLike] = None,
        dipole_position: Optional[ArrayLike] = None
    ) -> np.ndarray:
        """Calculates the angle field for a double vortex system.

        Parameters
        ----------
        dipole_vector : array_like, optional
            The dipole vector. If None, defaults to [size_x/3, 0].
        dipole_position : list, optional
            The position of the center of mass of the dipole. If None, defaults to the middle of the grid.
            
        Returns
        -------
        numpy.ndarray
            The calculated angle field for the double vortex system.

        Raises
        ------
        Exception
            If the dimension of the system is not 2.
        """

        if self.dim != 2:
            raise Exception("The dimension of the system must be 2 for a single point vortex.")

        if dipole_vector is None:
            dipole_vector = [self.size_x / 3, 0]

        if dipole_position is None:
            dipole_position = self.rmid
        
        # The field is calculated with the dipole in the middle of the grid, where the filter below is
        # centered, and is then moved an integer number of grid points to the desired position.
        dipole_position = np.array(dipole_position)
        Rx = round((self.rmid[0] - dipole_position[0]) / self.dx)
        Ry = round((self.rmid[1] - dipole_position[1]) / self.dy)
        dipole_position = dipole_position + np.array([Rx * self.dx, Ry * self.dy])

        theta = np.zeros(self.dims)
        theta += self.calc_angle_field_single_vortex(dipole_position - np.array(dipole_vector) / 2,
                                                            charge=-1)
        theta += self.calc_angle_field_single_vortex(dipole_position + np.array(dipole_vector) / 2, 
                                                            charge=1)

        # Convert the field to a complex field to make it fit the periodic boundary conditions
        amp = np.exp(1j * theta)

        # Filter the angle field
        width = 0.2 * np.min([self.size_x, self.size_y])
        radius = 0.4 * np.min([self.size_x, self.size_y])

        r2 = self.calc_distance_squared_to_point(self.rmid)
        filter = (1 + np.tanh((radius ** 2 - r2) / width ** 2)) / 2
        amp = amp * filter + (1 - filter)

        theta = np.angle(amp)

        # Roll the field so that the dipole center is at the desired position.
        theta = np.roll(theta, -Rx, axis=0)
        theta = np.roll(theta, -Ry, axis=1)

        return np.mod(theta + np.pi, 2 * np.pi) - np.pi

    def calc_angle_field_vortex_filament(
            self,
            position: Optional[ArrayLike] = None,
            charge: float = 1
    ) -> np.ndarray:
        """Calculate the angle field due to a single vortex filament aligned with the z acis

        Parameters
        ----------
        position : array_like, optional
            The position of the vortex. Defaults to None.
        charge : float, optional
            The charge of the vortex. Defaults to 1.

        Returns
        -------
        numpy.ndarray
            The angle field calculated for the vortex.

        Raises
        ------
        Exception
            If the dimension of the system is not 3.
        """
        if self.dim != 3:
            raise Exception("The dimension of the system must be 3 for a single vortex filament.")

        if position is None:
            position = [self.xmid, self.ymid]

        theta = charge * np.arctan2(self.y - position[1], self.x - position[0])

        return np.mod(theta + np.pi, 2 * np.pi) - np.pi



    def calc_angle_field_vortex_ring(
            self,
            position: Optional[ArrayLike] = None,
            radius: Optional[float] = None,
            normal_vector: ArrayLike = [0, 0, 1]
            ) -> np.ndarray:
        """Calculate the angle field for a vortex ring.
        
        Parameters
        ----------
        position : array_like, optional
            The position of the vortex ring. If None, defaults to the middle of the grid.
        radius : float, optional
            The radius of the vortex ring. If None, defaults to 1/3 of the minimum system size.
        normal_vector : numpy.ndarray, optional
            The normal vector of the vortex ring. Defaults to [0, 0, 1].
            
        Returns
        -------
        numpy.ndarray
            The calculated angle field for the vortex ring.
        """
        if position is None:
            position = self.rmid

        if radius is None:
            radius = np.min([self.size_x, self.size_y, self.size_z]) / 3

        if radius > np.min([self.size_x, self.size_y, self.size_z]) / 3:
            print("Warning: The radius of the suggested vortex ring is large."
                  "This can cause unwanted boundary effects.")

        n = normal_vector / np.linalg.norm(np.array(normal_vector))
        [X, Y, Z] = np.meshgrid(self.x, self.y, self.z, indexing='ij')

        # Add the vortices to the theta-field
        theta = 0

        # The field is calculated with the ring in the middle of the grid, where the filter below is
        # centered, and is then moved an integer number of grid points to the desired position.
        position = np.array(position)
        Rx = round((self.rmid[0] - position[0]) / self.dx)
        Ry = round((self.rmid[1] - position[1]) / self.dy)
        Rz = round((self.rmid[2] - position[2]) / self.dz)
        position = position + np.array([Rx * self.dx, Ry * self.dy, Rz * self.dz])

        m2 = n[0] * (X - position[0]) \
             + n[1] * (Y - position[1]) \
             + n[2] * (Z - position[2])

        m1 = np.sqrt(
            (X - position[0] - m2 * n[0]) ** 2
            + (Y - position[1] - m2 * n[1]) ** 2
            + (Z - position[2] - m2 * n[2]) ** 2
        )

        theta = theta + np.arctan2(m2, m1 + radius)
        theta = theta + np.arctan2(m2, m1 - radius)

        # Convert the field to a complex field to make it fit the periodic boundary conditions
        amp = np.exp(1j * theta)

        # Filter the angle field
        width = 0.2 * np.min([self.size_x, self.size_y, self.size_z])
        radius = 0.4 * np.min([self.size_x, self.size_y, self.size_z])
        # TODO: This radius shares name with the one defining the ring. May cause trouble down the line (Vidar 01.12.23)

        r2 = (self.x.reshape((self.xRes, 1, 1)) - self.xmid) ** 2 \
             + (self.y.reshape((1, self.yRes, 1)) - self.ymid) ** 2 \
             + (self.z.reshape((1, 1, self.zRes)) - self.zmid) ** 2

        filter = (1 + np.tanh((radius ** 2 - r2) / width ** 2)) / 2  # Goes from 1 to 0 continuously
        amp = amp * filter + (1 - filter)

        theta = np.angle(amp)

        # Roll the field so that the ring center is at the desired position.
        theta = np.roll(theta, -Rx, axis=0)
        theta = np.roll(theta, -Ry, axis=1)
        theta = np.roll(theta, -Rz, axis=2)

        return np.mod(theta + np.pi, 2 * np.pi) - np.pi

    def calc_wavenums(
            self, 
            x: np.ndarray
            ) -> np.ndarray:
        """Calculates the wavenumbers corresponding to the input position vectors given by x.

        Parameters
        ----------
        x : numpy.ndarray
            1D array of x-positions.

        Returns
        -------
        numpy.ndarray
            1D array of wavenumbers with all the modes for the given x-array,
            assuming periodicity from x[0] to x[0] over n intervals.

        Examples
        --------
        >>> x = np.array([-10, -5, 0, 5, 10])
        >>> k = instance_of_BaseSystem.calc_wavenums(self, x)
        >>> print(k)
        [ 0.          0.25132741  0.50265482 -0.50265482 -0.25132741]
        """
        n = len(x)

        high = (n - 1) // 2
        low = - (n // 2)

        l = n * (x[1] - x[0])

        k = np.concatenate((np.arange(0, high + 1), np.arange(low, 0))) * 2 * np.pi / l

        return k

    def calc_k2(self) -> np.ndarray:
        """Calculates the squared wavenumber.

        Parameters
        ----------
        None

        Returns
        -------
        numpy.ndarray
            The squared wavenumber.

        Notes
        -----
        The result depends only on self.k, which is fixed at grid setup,
        so it is computed once and cached. A copy is returned each call
        since some callers mutate the result in place.
        """
        if not hasattr(self, '_k2_cache'):
            self._k2_cache = sum([self.k[i] ** 2 for i in range(len(self.k))])
        return self._k2_cache.copy()

    def calc_gaussian_filter_f(self, a0: Optional[float] = None) -> np.ndarray:
        """Calculate Gaussian filter in Fourier space.

        This method computes a Gaussian filter in Fourier space using the formula:
        exp(-1/2 * a0^2 * k^2) where k^2 is the squared wavenumber.

        Parameters
        ----------
        a0 : float, optional
            Filter width parameter. If None, uses the instance's a0 attribute.

        Returns
        -------
        numpy.ndarray
            The Gaussian filter in Fourier space.

        Notes
        -----
        The filter is calculated using the squared wavenumber obtained from 
        the calc_k2() method.
        """

        if a0 is None:
            a0 = self.a0

        return np.exp(-1 / 2 * a0 ** 2 * self.calc_k2())

    def calc_coarse_grain(self, field: np.ndarray, width: Optional[float] = None) -> np.ndarray:
        """Calculate the coarse-grained field using a Gaussian filter.

        Parameters
        ----------
        field : numpy.ndarray
            The field to be coarse-grained.
        width : float, optional
            The width of the Gaussian filter. If None, uses the instance's a0 attribute.

        Returns
        -------
        numpy.ndarray
            The coarse-grained field.

        Notes
        -----
        The method applies a Gaussian filter in Fourier space to the input field.
        """
        
        if width is None:
            width = self.a0

        # Check if field is complex or real
        if np.iscomplexobj(field):
            # For complex fields, apply the filter to real and imaginary parts
            return self.ifft(self.fft(field) * self.calc_gaussian_filter_f(width))
        else:
            # For real fields, ensure the output remains real
            return np.real(self.ifft(self.fft(field) * self.calc_gaussian_filter_f(width)))

    def calc_determinant_field(self, psi: Union[list[np.ndarray], np.ndarray]) -> np.ndarray:
        """Calculate the determinant transformation of a given field.

        The D-field used in the calculation of the topologicel defect density fields. 
        See the ComFiT documentation for more information:
        https://comfitlib.com/TopologicalDefects/
        
        Parameters
        ----------
        psi : list of numpy.ndarray
            A list of two psi fields.
        
        Returns
        -------
        numpy.ndarray
            The determinant field.
        """
        
        if self.dim == 2:
            if len(psi) == 2:
                psi_f = [sp.fft.fftn(psi[0]), sp.fft.fftn(psi[1])]

                return np.real(
                    sp.fft.ifftn(self.dif[0] * psi_f[0]) * sp.fft.ifftn(self.dif[1] * psi_f[1]) -
                    sp.fft.ifftn(self.dif[1] * psi_f[0]) * sp.fft.ifftn(self.dif[0] * psi_f[1]))
            
        elif self.dim == 3:
            if len(psi) == 2:
                psi_f = [sp.fft.fftn(psi[0]), sp.fft.fftn(psi[1])]

                result = np.array([
                    sp.fft.ifftn(self.dif[1] * psi_f[0]) * sp.fft.ifftn(self.dif[2] * psi_f[1]) -
                    sp.fft.ifftn(self.dif[2] * psi_f[0]) * sp.fft.ifftn(self.dif[1] * psi_f[1]),
                    -sp.fft.ifftn(self.dif[0] * psi_f[0]) * sp.fft.ifftn(self.dif[2] * psi_f[1]) +
                    sp.fft.ifftn(self.dif[2] * psi_f[0]) * sp.fft.ifftn(self.dif[0] * psi_f[1]),
                    sp.fft.ifftn(self.dif[0] * psi_f[0]) * sp.fft.ifftn(self.dif[1] * psi_f[1]) -
                    sp.fft.ifftn(self.dif[1] * psi_f[0]) * sp.fft.ifftn(self.dif[0] * psi_f[1])
                ], dtype='float64')
                #TODO: verify that this is correct to specify as float64. (vidar 26.12.23)

                return np.array(result)

    def calc_defect_density(self, psi: Union[list[np.ndarray], np.ndarray], psi0: Union[float, np.ndarray] = 1) -> np.ndarray:
        """Calculate the defect density of a given psi field.
        
        Parameters
        ----------
        psi : list of numpy.ndarray
            A list of two psi fields.
        psi0 : float, optional
            The value of psi0. Default is 1.
            
        Returns
        -------
        numpy.ndarray
            The defect density of the psi field.
        """

        return 1 / (np.pi * psi0 ** 2) * self.calc_determinant_field(psi)

    def calc_defect_density_singular(self, psi: Union[list[np.ndarray], np.ndarray], psi0: float = 1) -> np.ndarray:
        """Calculate the singular defect density for a given psi field.

        Parameters
        ----------
        psi : numpy.ndarray
            The field psi.
        psi0 : float, optional
            The reference value of psi. Default is 1.

        Returns
        -------
        numpy.ndarray
            The defect density for the given psi value.
        """
        return self.calc_determinant_field(psi) * self.calc_delta_function(psi, psi0)

    def calc_defect_velocity_field(
        self,
        psi: Union[list[np.ndarray], np.ndarray],
        dt_psi: Union[list[np.ndarray], np.ndarray]
    ) -> list[np.ndarray]:
        """Calculate the velocity field of the defects in the psi field.

        Parameters
        ----------
        psi : list of numpy.ndarray
            The psi field.
        dt_psi : list of numpy.ndarray
            The time derivative of the psi field.

        Returns
        -------
        list of numpy.ndarray
            The velocity field of the defects.
        """
        if self.dim == 2:
            if len(psi) == 2:
                # Input to exclude region
                threshold = 0.4

                psi_f = [sp.fft.fftn(psi[0]), sp.fft.fftn(psi[1])]

                dx_psi0 = sp.fft.ifftn(self.dif[0] * psi_f[0])
                dy_psi1 = sp.fft.ifftn(self.dif[1] * psi_f[1])
                dx_psi1 = sp.fft.ifftn(self.dif[0] * psi_f[1])
                dy_psi0 = sp.fft.ifftn(self.dif[1] * psi_f[0])

                denominator = np.real(dx_psi0 * dy_psi1 - dx_psi1 * dy_psi0)

                denominator_max = np.max(abs(denominator))
                region_to_ignore = abs(denominator) < threshold * denominator_max

                # Solves dt_psi[n] + V . grad(psi[n]) = 0 for V. The factor -2 in the
                # 3D case below is cancelled by the factor 2 in its denominator.
                Vx = -np.real(dt_psi[0] * dy_psi1 - dt_psi[1] * dy_psi0) / denominator
                Vy = -np.real(-dt_psi[0] * dx_psi1 + dt_psi[1] * dx_psi0) / denominator

                Vx[region_to_ignore] = 0
                Vy[region_to_ignore] = 0

                return [Vx, Vy]

        elif self.dim == 3:
            if len(psi) == 2:
                # Input to exclude region
                threshold = 0.4

                psi_f = [sp.fft.fftn(psi[0]), sp.fft.fftn(psi[1])]

                dx_psi0 = sp.fft.ifftn(self.dif[0] * psi_f[0])
                dy_psi0 = sp.fft.ifftn(self.dif[1] * psi_f[0])
                dz_psi0 = sp.fft.ifftn(self.dif[2] * psi_f[0])

                dx_psi1 = sp.fft.ifftn(self.dif[0] * psi_f[1])
                dy_psi1 = sp.fft.ifftn(self.dif[1] * psi_f[1])
                dz_psi1 = sp.fft.ifftn(self.dif[2] * psi_f[1])


                denominator = 2 * (dx_psi1 ** 2 * (dy_psi0 ** 2 + dz_psi0 ** 2) + (
                            dy_psi1 * dz_psi0 - dy_psi0 * dz_psi1) ** 2 -
                                   2 * dx_psi0 * dx_psi1 * (dy_psi0 * dy_psi1 + dz_psi0 * dz_psi1) +
                                   dx_psi0 ** 2 * (dy_psi1 ** 2 + dz_psi1 ** 2))

                Vx = -2 * np.real((
                          (-dx_psi1 * (dy_psi0 * dy_psi1 + dz_psi0 * dz_psi1) +
                           dx_psi0 * (dy_psi1 ** 2 + dz_psi1 ** 2)) * dt_psi[0] +
                          (dx_psi1 * (dy_psi0 ** 2 + dz_psi0 ** 2) -
                           dx_psi0 * (dy_psi0 * dy_psi1 + dz_psi0 * dz_psi1)) * dt_psi[1]
                                  )/denominator)
                Vy = -2 * np.real((
                          (dx_psi1 ** 2 * dy_psi0 - dx_psi0 * dx_psi1 * dy_psi1 +
                           dz_psi1 * (-dy_psi1 * dz_psi0 + dy_psi0 * dz_psi1)) * dt_psi[0] +
                          (-dx_psi0 * dx_psi1 * dy_psi0 + dx_psi0 ** 2 * dy_psi1 +
                           dz_psi0 * (dy_psi1 * dz_psi0 - dy_psi0 * dz_psi1)) * dt_psi[1]
                                  ) / denominator)

                Vz = -2 * np.real((
                          ((dx_psi1 ** 2 + dy_psi1 ** 2) * dz_psi0 - (
                                      dx_psi0 * dx_psi1 + dy_psi0 * dy_psi1) * dz_psi1) * dt_psi[0] +
                          (-(dx_psi0 * dx_psi1 + dy_psi0 * dy_psi1) * dz_psi0 + (
                                      dx_psi0 ** 2 + dy_psi0 ** 2) * dz_psi1) * dt_psi[1]
                                ) / denominator)

                denominator_max = np.max(abs(denominator))
                region_to_ignore = abs(denominator) < threshold * denominator_max

                Vx[region_to_ignore] = 0
                Vy[region_to_ignore] = 0
                Vz[region_to_ignore] = 0

                return [Vx, Vy, Vz]

    def calc_defect_current_density(
            self,
            psi: Union[list[np.ndarray], np.ndarray],
            dt_psi: Union[list[np.ndarray], np.ndarray],
            psi0: Union[float, np.ndarray] = 1
            ) -> list[np.ndarray]:
        """Calculates the conserved current of the superfluid density.

        Parameters
        ----------
        psi : numpy.ndarray
            The vector field that we find the density of.
        dt_psi : numpy.ndarray
            The time derivative of psi.
        psi0 : float or numpy.ndarray, optional
            The equilibrium state. Default is 1.

        Returns
        -------
        list of numpy.ndarray
            Components of the conserved current.
        """
        if self.dim == 2:
            if len(psi) == 2:
                psi_f = [sp.fft.fftn(psi[0]), sp.fft.fftn(psi[1])]

                dx_psi0 = sp.fft.ifftn(self.dif[0] * psi_f[0])
                dy_psi1 = sp.fft.ifftn(self.dif[1] * psi_f[1])
                dx_psi1 = sp.fft.ifftn(self.dif[0] * psi_f[1])
                dy_psi0 = sp.fft.ifftn(self.dif[1] * psi_f[0])

                Jx = -  np.real(dt_psi[0] * dy_psi1 - dt_psi[1] * dy_psi0) / (psi0 ** 2 * np.pi)
                Jy = - np.real(-dt_psi[0] * dx_psi1 + dt_psi[1] * dx_psi0) / (psi0 ** 2 * np.pi)

                return [Jx, Jy]

    def calc_delta_function(self, psi: Union[list[np.ndarray], np.ndarray], psi0: float = 1) -> np.ndarray:
        """Calculate the delta function for a given wavefunction.

        Parameters
        ----------
        psi : list of numpy.ndarray
            The wavefunction.
        psi0 : float, optional
            The width of the wavefunction. Default is 1.

        Returns
        -------
        numpy.ndarray
            The value of the delta function.
        """
        width = psi0 / 2
        n = len(psi)
        if self.dim in (2, 3):
            if n == 2:
                psi2 = psi[0] ** 2 + psi[1] ** 2
                return 1 / (2 * np.pi * width ** 2) * np.exp(-psi2 / (2 * width ** 2))

    def calc_region_interval(self, a: float, b: float) -> np.ndarray:
        """Calculate a boolean array indicating whether a point is within an interval.
        
        Parameters
        ----------
        a : float
            The lower bound of the interval.
        b : float
            The upper bound of the interval.
        
        Returns
        -------
        numpy.ndarray
            A boolean array indicating whether a point is within the interval.
            
        Raises
        ------
        Exception
            If the lower bound is greater than the upper bound or if the dimension of the system is not 1.
        """
        if not (a <= b):
            raise Exception("The lower bound must be less than or equal to the upper bound.")
        
        if not (self.dim == 1):
            raise Exception("This function is only valid for 1D systems.")
        
        return (a <= self.x) & (self.x <= b)
        

    def calc_region_disk(self, position: ArrayLike, radius: float) -> np.ndarray:
        """Calculates a boolean array indicating whether a point is within a disk of a given radius.
        
        Parameters
        ----------
        position : array_like
            The position of the disk
        radius : float
            The radius of the disk
        
        Returns
        -------
        numpy.ndarray
            A boolean array indicating whether a point is within the disk.
            
        Raises
        ------
        Exception
            If the dimension of the system is not 2.
        """
        if self.dim == 2:
            return self.calc_distance_squared_to_point(position) <= radius ** 2

        else:
            raise Exception("Not valid for other dimensions.")

    def calc_region_ball(self, 
            position: ArrayLike, 
            radius: float) -> np.ndarray:
        """Calculate a boolean array indicating whether a point is within a ball of a given radius.
        
        Parameters
        ----------
        position : array_like
            The position of the ball
        radius : float
            The radius of the ball
        
        Returns
        -------
        numpy.ndarray
            A boolean array indicating whether a point is within the ball.
            
        Raises
        ------
        Exception
            If the dimension of the system is not 3.
        """
        if self.dim == 3:
            return self.calc_distance_squared_to_point(position) <= radius ** 2

        else:
            raise Exception("Not valid for other dimensions.")

    def calc_gaussian(self, 
            position: Optional[ArrayLike] = None, 
            width: Optional[float] = None, 
            top: Optional[float] = None,
            value: Optional[float] = None) -> np.ndarray:
        """Calculate the Gaussian function.
        
        Parameters
        ----------
        position : list or array, optional
            The center position of the Gaussian. If None, uses the middle of the grid.
        width : float, optional
            The width of the Gaussian. If None, uses the system's a0 parameter.
        top : float, optional
            The maximum value of the Gaussian function.
        value : float, optional
            The integrated value of the Gaussian function.
            If neither top nor value is provided, the function will be normalized to 1.
        
        Returns
        -------
        numpy.ndarray
            The Gaussian function evaluated on the grid.
        
        Notes
        -----
        If top is provided, it scales the height of the Gaussian.
        If value is provided, it scales the integral of the Gaussian.
        """

        if position is None:
            position = self.rmid
        if width is None:
            width = self.a0

        r2 = self.calc_distance_squared_to_point(position)

        if top is not None:
            return top * np.exp(-r2 / (2 * width ** 2))

        if value is None:
            value =1

        return value*(2*np.pi*width**2)**(-self.dim/2)*np.exp(-r2/(2*width**2))

    def calc_distance_squared_to_point(self, position: ArrayLike) -> np.ndarray:
        """Calculate the squared distance from each point in the grid to a specified position.

        Parameters
        ----------
        position : float or array_like
            The target position. Should be a single float for 1D systems or a list of floats for higher dimensions.

        Returns
        -------
        np.ndarray
            An array of the same dimensionality as the system containing the squared distance 
            from each grid point to the specified position. The shape matches the grid resolution.

        Notes
        -----
        This method accounts for periodic boundary conditions by calculating distances in each
        dimension considering the original position, and positions shifted by +/- the system size.
        It then takes the minimum of these distances to find the shortest path under periodicity.
        """

        if self.dim == 1:
            position = [position]
        
        rx2m = (self.x - position[0] - self.size_x) ** 2
        rx2 = (self.x - position[0]) ** 2
        rx2p = (self.x - position[0] + self.size_x) ** 2

        r2 = np.min(np.stack((rx2m, rx2, rx2p)), axis=0).reshape((self.xRes))

        if self.dim > 1:
            r2 = r2.reshape((self.xRes, 1))

            ry2m = (self.y - position[1] - self.size_y) ** 2
            ry2 = (self.y - position[1]) ** 2
            ry2p = (self.y - position[1] + self.size_y) ** 2
            ry2 = np.min(np.stack((ry2m, ry2, ry2p)), axis=0).reshape((1, self.yRes))

            r2 = r2 + ry2
        
        if self.dim > 2:
            r2 = r2.reshape((self.xRes, self.yRes, 1))
            
            rz2m = (self.z - position[2] - self.size_z) ** 2
            rz2 = (self.z - position[2]) ** 2
            rz2p = (self.z - position[2] + self.size_z) ** 2
            rz2 = np.min(np.stack((rz2m, rz2, rz2p)), axis=0).reshape((1, 1, self.zRes))

            r2 = r2 + rz2

        return r2

    def calc_region_cylinder(
        self,
        position: ArrayLike,
        radius: float,
        normal_vector: ArrayLike,
        height: float
    ) -> np.ndarray:
        """Calculates a boolean array indicating whether a point is within a cylinder of a given radius and height.
        
        Parameters
        ----------
        position : list[float]
            The position of the cylinder
        radius : float
            The radius of the cylinder
        normal_vector : np.ndarray
            The normal vector of the cylinder
        height : float
            The height of the cylinder
        
        Returns
        -------
        np.ndarray
            A boolean array indicating whether a point is within the cylinder.
            
        Raises
        ------
        Exception
            If the dimension of the system is not 3.
        """

        if self.dim == 3:
            t = normal_vector / np.linalg.norm(np.array(normal_vector))

            rx = (self.x - position[0])
            # Points that are further away than half the size of the box are moved to the other side
            rx[rx > self.size_x / 2] = rx[rx > self.size_x / 2] - self.size_x
            rx[rx < -self.size_x / 2] = rx[rx < -self.size_x / 2] + self.size_x

            ry = (self.y - position[1])
            ry[ry > self.size_y / 2] = ry[ry > self.size_y / 2] - self.size_y
            ry[ry < -self.size_y / 2] = ry[ry < -self.size_y / 2] + self.size_y

            rz = (self.z - position[2])
            rz[rz > self.size_z / 2] = rz[rz > self.size_z / 2] - self.size_z
            rz[rz < -self.size_z / 2] = rz[rz < -self.size_z / 2] + self.size_z

            zt = rx * t[0] + ry * t[1] + rz * t[2]

            # Project to perpendicular plane vector
            Rt2 = (rx - zt * t[0]) ** 2 + (ry - zt * t[1]) ** 2 + (rz - zt * t[2]) ** 2

            return (zt ** 2 <= height ** 2) & (Rt2 <= radius ** 2)

        else:
            raise Exception("Not valid for other dimensions.")

    def calc_integrate_field(self, field: np.ndarray, region: Optional[np.ndarray] = None) -> float:
        """Calculates the integrated field value within a specified region.
        
        Parameters
        ----------
        field : numpy.ndarray
            The field array to integrate.
        region : numpy.ndarray, optional
            Boolean array that is True in the region to integrate over.
            If None, integrates over the entire field.
        
        Returns
        -------
        float
            The integrated field value within the region.
            
        Raises
        ------
        Exception
            If the dimension of the field is not compatible.
        """

        if region is None:
            return np.sum(field) * self.dV
        else:
            return np.sum(field[region]) * self.dV

    def calc_integrating_factors_f_and_solver(
            self,
            omega_f: np.ndarray,
            method: Literal["ETD2RK", "ETD4RK"]
            ) -> tuple[list[np.ndarray], Callable]:
        """Calculates the integrating factors and the solver for the evolution equation.
        
        Parameters
        ----------
        omega_f : numpy.ndarray
            The value of omega_f in Fourier space.
        method : {'ETD2RK', 'ETD4RK'}
            The method used for evolution.
        
        Returns
        -------
        tuple
            A tuple containing: integrating_factors_f : list (The integrating 
            factors for the selected method), solver : function (The 
            corresponding solver function for the evolution equation).
                
        Raises
        ------
        Exception
            If the specified method is not implemented.
        """
        if method == 'ETD2RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD2RK(omega_f)
            solver = self.evolve_ETD2RK_loop

        elif method == 'ETD4RK':
            integrating_factors_f = self.calc_evolution_integrating_factors_ETD4RK(omega_f)
            solver = self.evolve_ETD4RK_loop
        else:
            raise Exception("This method is not implemented.")

        return integrating_factors_f, solver

    def calc_advect_field(
        self,
        field: np.ndarray,
        u: Union[list[np.ndarray], np.ndarray],
        field_f: Optional[np.ndarray] = None,
        order: int = 3
    ) -> np.ndarray:
        """Advects field according to the provided displacement field u.
        
        Uses a Taylor expansion up to specified order to compute the advection.
        
        Parameters
        ----------
        field : np.ndarray
            The field to be advected.
        u : np.ndarray
            Displacement field.
        field_f : np.ndarray, optional
            Fourier transform of the field. If None, it will be calculated.
        order : int, default=3
            Order of the Taylor expansion. Must be less than or equal to 3.
            
        Returns
        -------
        np.ndarray
            The field after advection by u.
            
        Raises
        ------
        ValueError
            If the order of the Taylor expansion is greater than 3.
        """

        if order > 3:
            raise ValueError("The order of the taylor expansion must be less than or equal to 3.")

        if field_f is None:
            field_f = self.fft(field)

        if order > 0:
            for i in range(self.dim):
                # Calculate the derivative
                difield = self.ifft(self.dif[i]*field_f)
                # Advect the PFC
                field = field - u[i]*difield

        if order > 1:
            for i in range(self.dim):
                for j in range(i, self.dim):
                    # Calculate the derivative
                    dijfield = self.ifft(self.dif[i]*self.dif[j]*field_f)
                    # Advect the PFC
                    field = field + tool_multinom(i,j)*u[i]*u[j]*dijfield

        if order > 2:
            for i in range(self.dim):
                for j in range(i, self.dim):
                    for k in range(j, self.dim):
                        # Calculate the derivative
                        dijkfield = self.ifft(self.dif[i]*self.dif[j]*self.dif[k]*field_f)
                        # Advect the PFC
                        field = field - tool_multinom(i,j,k)*u[i]*u[j]*u[k]*dijkfield

        return field

    # def calc_advect_field_alot(
    #     self,
    #     field: np.ndarray,
    #     u: np.ndarray,
    #     field_f: Optional[np.ndarray] = None,
    #     order: int = 3
    # ) -> np.ndarray:

    # if self.dim == 2:
        
    #     Ux = u[0]/self.dx
    #     Uy = u[1]/self.dy



    def calc_evolution_integrating_factors_ETD2RK(self, omega_f: np.ndarray, tol: float = 10 ** (-5)) -> list[np.ndarray]:
        """Calculates integrating factors for ETD2RK.
        
        Parameters
        ----------
        omega_f : numpy.ndarray
            The value of omega_f in Fourier space.
        tol : float, optional
            Tolerance for when to expand the integrating factors that divide by omega.
            Default is 10^-5.
        
        Returns
        -------
        list
            The list of integrating factors for the ETD2RK method.
        """
        integrating_factors_f = [0, 0, 0]

        integrating_factors_f[0] = np.exp(omega_f * self.dt)
        If1 = integrating_factors_f[0]

        integrating_factors_f[1] = np.divide(If1 - 1, omega_f, 
                                    out=np.full_like(omega_f, self.dt), #Small omega_f * self.dt values are set to low value limit
                                    where=np.abs(omega_f) * self.dt >= tol)

        integrating_factors_f[2] = np.divide(If1 - 1 - omega_f * self.dt, self.dt * omega_f ** 2,
                                    out=np.full_like(omega_f, self.dt / 2), #Small omega_f * self.dt values are set to low value limit
                                    where=np.abs(omega_f) * self.dt >= tol)

        return integrating_factors_f

    def calc_evolution_integrating_factors_ETD4RK(self, omega_f: np.ndarray, tol: float = 0.5) -> list[np.ndarray]:
        """Calculate the evolution integrating factors using the ETDRK4 method.
            
        Parameters
        ----------
        omega_f : numpy.ndarray
            The value of omega_f in Fourier space.
        tol : float, optional
            Value of abs(omega_f)*dt below which the integrating factors that divide by
            omega_f are evaluated from their power series. The closed-form expressions
            lose precision to cancellation when omega_f*dt is small. Default is 0.5.
             
        Returns
        -------
        list
            The list of integrating factors for the ETD4RK method.
        """
        omega_f = np.asarray(omega_f)
        z = omega_f * self.dt
        small = np.abs(z) < tol

        def evaluate(closed_form: Callable, series_coefficient: Callable[[int], float]) -> np.ndarray:
            result = np.zeros_like(z)
            z_large = z[~small]
            result[~small] = closed_form(z_large, np.exp(z_large))
            # Horner evaluation of sum_n series_coefficient(n) * z**n
            z_small = z[small]
            series = np.zeros_like(z_small)
            for n in reversed(range(20)):
                series = series * z_small + series_coefficient(n)
            result[small] = series
            return self.dt * result

        def phi(k: int, n: int) -> float:
            """Coefficient of z**n in the function phi_k(z) = sum_n z**n / (n+k)!"""
            return 1 / factorial(n + k)

        return [
            np.exp(z / 2),
            evaluate(lambda z, exp_z: (np.exp(z / 2) - 1) / z,
                     lambda n: phi(1, n) / 2 ** (n + 1)),
            np.exp(z),
            evaluate(lambda z, exp_z: (-4 - z + exp_z * (4 - 3 * z + z ** 2)) / z ** 3,
                     lambda n: phi(1, n) - 3 * phi(2, n) + 4 * phi(3, n)),
            evaluate(lambda z, exp_z: 2 * (2 + z + exp_z * (-2 + z)) / z ** 3,
                     lambda n: 2 * phi(2, n) - 4 * phi(3, n)),
            evaluate(lambda z, exp_z: (-4 - 3 * z - z ** 2 + exp_z * (4 - z)) / z ** 3,
                     lambda n: 4 * phi(3, n) - phi(2, n)),
        ]

    def _calc_region_around_index(self, position_index: tuple, radius: float) -> np.ndarray:
        """Calculate the region within a given radius of a grid point (disk in 2D, ball in 3D).

        Parameters
        ----------
        position_index : tuple
            The index of the grid point.
        radius : float
            The radius of the region.

        Returns
        -------
        numpy.ndarray
            A boolean array indicating whether a point is within the region.
        """
        coordinates = [self.x, self.y, self.z][:self.dim]
        position = [coordinate.flatten()[index] for coordinate, index in zip(coordinates, position_index)]

        if self.dim == 2:
            return self.calc_region_disk(position=position, radius=radius)
        else:
            return self.calc_region_ball(position=position, radius=radius)

    def _calc_defect_position(
        self,
        defect_density: np.ndarray,
        region_to_integrate: np.ndarray,
        position_index: tuple
    ) -> list:
        """Calculate the position of a defect as the center of its defect density.

        Parameters
        ----------
        defect_density : numpy.ndarray
            The defect density field.
        region_to_integrate : numpy.ndarray
            A boolean array giving the region around the defect.
        position_index : tuple
            The index of the grid point the region is centered on.

        Returns
        -------
        list
            The position of the defect.
        """
        field_to_integrate = region_to_integrate * defect_density
        field_to_integrate = field_to_integrate / np.sum(field_to_integrate)

        coordinates = [self.x, self.y, self.z][:self.dim]
        midpoints = [self.xmid, self.ymid, self.zmid][:self.dim]
        spacings = [self.dx, self.dy, self.dz][:self.dim]

        # Roll the field so that the defect node is at the center
        shifts = []
        for axis in range(self.dim):
            shift = round((coordinates[axis].flatten()[position_index[axis]] - midpoints[axis]) / spacings[axis])
            field_to_integrate = np.roll(field_to_integrate, -shift, axis=axis)
            shifts.append(shift)

        return [np.sum(field_to_integrate * coordinates[axis]) + shifts[axis]*spacings[axis]
                for axis in range(self.dim)]

    def calc_defect_nodes(
        self,
        defect_density: np.ndarray,
        charge_tolerance: Optional[float] = None,
        integration_radius: Optional[float] = None
    ) -> list[dict[str, Any]]:
        """Calculate the positions and charges of defect nodes based on the defect density.
        
        Parameters
        ----------
        defect_density : numpy.ndarray
            The defect density field. A positive scalar field to be integrated.
        charge_tolerance : float, optional
            The minimum charge value to consider as a defect. If None, uses default values based on dimension.
        integration_radius : float, optional
            The radius to use for integrating around potential defects. If None, uses default values based on dimension.
        
        Returns
        -------
        list
            A list of dictionaries representing the defect nodes. Each dictionary contains:
            - 'position_index': The position index of the defect node in the defect density array.
            - 'position': The physical position of the defect node.
            
        Raises
        ------
        Exception
            If the defect density is not a positive scalar field.
        """

        if not (defect_density>=0).all():
            raise Exception("Defect density must be a positive real scalar field.")

        defect_nodes = []

        if self.dim == 2:
            if charge_tolerance is None:
                charge_tolerance = 0.2
            if integration_radius is None:
                integration_radius = self.a0

        elif self.dim == 3:
            if charge_tolerance is None:
                charge_tolerance = 0.5*self.a0**2
                # print("charge tolerance",charge_tolerance)
            if integration_radius is None:
                integration_radius = 2*self.a0

        #Region to search for defect nodes
        region_to_search = np.ones(self.dims)

        # Calculate the point where defect density is largest
        position_index = np.unravel_index(np.argmax(defect_density*region_to_search), defect_density.shape)

        # Integrate the defect density around this point (i.e. in a disk/ball around)
        region_to_integrate = self._calc_region_around_index(position_index,
                                        radius=integration_radius)

        charge = self.calc_integrate_field(defect_density, region_to_integrate)

        # print("Charge: ", charge)
        # print("Charge tolerance: ", charge_tolerance)

        while charge > charge_tolerance:
            defect_node = {}
            defect_node['position_index'] = position_index

            defect_node['position'] = self._calc_defect_position(defect_density, region_to_integrate, position_index)

            # print("Defect node position: ", defect_node['position'])
            defect_nodes.append(defect_node)

            region_to_exclude_from_search = self._calc_region_around_index(position_index,
                                        radius=2*integration_radius)
        
            region_to_search[region_to_exclude_from_search] = 0

            position_index = np.unravel_index(np.argmax(defect_density*region_to_search), defect_density.shape)

            region_to_integrate = self._calc_region_around_index(position_index,
                                        radius=integration_radius)
            
            charge = self.calc_integrate_field(defect_density, region_to_integrate)

        return defect_nodes