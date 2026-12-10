import numpy as np

def generate_gaussian_bunch(num_particles, emittance, alpha, beta):
    # Calculate the third Twiss parameter, gamma
    gamma = (1 + alpha ** 2) / beta
    # Define the beam covariance (Sigma) matrix elements
    sigma_11 = beta * emittance  # Variance of x
    sigma_12 = -alpha * emittance  # Covariance of x and x'
    sigma_22 = gamma * emittance  # Variance of x'

    cov_matrix = [[sigma_11, sigma_12], [sigma_12, sigma_22]]

    # Beam centroid centered around zero mean (ideal trajectory)
    mean = [0, 0]

    # Generate the bivariate normal distribution
    x_xp_particles = np.random.multivariate_normal(mean, cov_matrix, num_particles)

    return x_xp_particles