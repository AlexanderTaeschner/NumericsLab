//--------------------------------------------------------------------------
// <copyright file="RandomNumbers.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

namespace NumericsLab.Random;

/// <summary>
/// Generate random numbers.
/// </summary>
public class RandomNumbers
{
    /// <summary>
    /// Radom number generator.
    /// </summary>
    private readonly System.Random _random = new();

    /// <summary>
    /// This function returns a double precision floating point number
    /// uniformly distributed in the range [0,1). The range includes
    /// 0.0 but excludes 1.0.
    /// </summary>
    /// <returns>Uniformly distributed number in the range [0,1).</returns>
    public double UniformNumber() => _random.NextDouble();

    /// <summary>
    /// This function returns a double precision floating point number
    /// uniformly distributed in the range (0,1). The range excludes
    /// 0.0 and 1.0.
    /// </summary>
    /// <returns>Uniformly distributed number in the range (0,1).</returns>
    public double UniformPositiveNumber()
    {
        while (true)
        {
            double u = UniformNumber();
            if (u > 0.0)
            {
                return u;
            }
        }
    }

    /// <summary>
    /// This function returns a Gaussian random variate, with mean mu
    /// and standard deviation sigma. This function uses the polar Box-Muller
    /// algorithm. [see NR].
    /// </summary>
    /// <param name="mean">Mean of the gaussian distribution.</param>
    /// <param name="sigma">Standard deviation of the gaussian distribution.</param>
    /// <returns>A Gaussian random variate.</returns>
    public double GaussianNumber(double mean, double sigma)
    {
        double x, y, r2;

        do
        {
            /* choose x,y in uniform square (-1,-1) to (+1,+1) */
            x = -1.0 + (2.0 * UniformPositiveNumber());
            y = -1.0 + (2.0 * UniformPositiveNumber());

            /* see if it is in the unit circle */
            r2 = (x * x) + (y * y);
        }
        while (r2 > 1.0 || r2.Equals(0.0));

        /* Box-Muller transform */
        return (sigma * y * Math.Sqrt(-2.0 * Math.Log(r2) / r2)) + mean;
    }

    /// <summary>
    /// This function returns a random variate from the gamma distribution
    /// with specified mean, shape, and scale parameter.
    /// </summary>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>Random variate from the gamma distribution.</returns>
    public double GammaNumber(double mean, double shape, double scale)
        => GammaNumber(shape, scale) - (shape * scale) + mean;

    /// <summary>
    /// This function returns a random variate from the gamma distribution
    /// with specified shape and scale parameter.
    /// (see http://doi.acm.org/10.1145/358407.358414).
    /// </summary>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="theta">Scale parameter of the distribution.</param>
    /// <returns>Random variate from the gamma distribution.</returns>
    public double GammaNumber(double shape, double theta)
    {
        if (shape < 1)
        {
            double u = UniformPositiveNumber();
            return GammaNumber(shape + 1.0, theta) * Math.Pow(u, 1.0 / shape);
        }

        double d;
        double v;

        while (true)
        {
            d = shape - (1.0 / 3.0);
            double c = Math.Sqrt(9.0 * d);
            c = 1.0 / c;

            double x;
            do
            {
                x = GaussianNumber(0.0, 1.0);
                v = 1.0 + (c * x);
            }
            while (v <= 0.0);

            v = v * v * v;

            double u = UniformPositiveNumber();

            double x2 = x * x;

            if ((u < 1.0 - (0.0331 * x2 * x2)) ||
                (Math.Log(u) < (0.5 * x2) + (d * (1.0 - v + Math.Log(v)))))
            {
                break;
            }
        }

        return d * v * theta;
    }
}