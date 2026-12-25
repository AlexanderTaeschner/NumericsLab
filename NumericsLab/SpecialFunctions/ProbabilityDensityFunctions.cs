//--------------------------------------------------------------------------
// <copyright file="ProbabilityDensityFunctions.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

namespace NumericsLab;

/// <content>
/// Class for the calculation of specific probability density functions.
/// </content>
public static partial class SpecialFunctions
{
    /// <summary>
    /// This function computes the probability density p(x) at x for a
    /// Gaussian distribution with mean mu and standard deviation sigma,
    /// using the formula:
    /// p(x) dx = {1 \over \sqrt{2 \pi \sigma^2}} \exp (-x^2 / 2\sigma^2) dx.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="sigma">Standard deviation of the distribution.</param>
    /// <returns>The pdf p(x) for a Gaussian distribution.</returns>
    public static double NormalPdf(double argument, double mean, double sigma)
    {
        const double InversSqrt2Pi = 0.3989422804014326779399461;
        double inversSigma = 1.0 / sigma;

        double standardX = (argument - mean) * inversSigma;
        double standardX2 = Math.Sqr(standardX);

        return inversSigma * InversSqrt2Pi * Math.Exp(-0.5 * standardX2);
    }

    /// <summary>
    /// This function computes the cumulative distribution function for a
    /// Gaussian distribution with mean mu and standard deviation sigma.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="sigma">Standard deviation of the distribution.</param>
    /// <returns>The CDF for a Gaussian distribution.</returns>
    public static double NormalCdf(double argument, double mean, double sigma)
        => NormalCdf((argument - mean) / sigma);

    /// <summary>
    /// This function computes the cumulative distribution function for a
    /// Gaussian distribution with mean 0 and standard deviation 1.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <returns>The CDF for a Gaussian distribution.</returns>
    public static double NormalCdf(double argument)
        => 0.5 * (1.0 + SpecialFunctions.ErrorFunction(argument * 0.5 * Math.Sqrt(2)));

    /// <summary>
    /// Calculates the probability for a Gaussian distribution that the
    /// random variable X takes on a value between the
    /// specified lower and upper limit.
    /// </summary>
    /// <param name="lowerLimit">Lower limit.</param>
    /// <param name="upperLimit">Upper limit.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="sigma">Standard deviation of the distribution.</param>
    /// <returns>The calculated probability.</returns>
    public static double NormalProbability(double lowerLimit, double upperLimit, double mean, double sigma)
        => NormalCdf(upperLimit, mean, sigma) - NormalCdf(lowerLimit, mean, sigma);

    /// <summary>
    /// This function computes the probability density p(x) at x for a
    /// Gamma distribution with specified mean, shape and scale parameter,
    /// using the formula:
    /// p(x) dx = {1 \over \Gamma(k) scale^shape} (x + shape*scale - mean)^{shape-1} e^{-(x + shape*scale - mean)/scale} dx.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>The pdf p(x) for a Gamma distribution.</returns>
    public static double GammaPdf(double argument, double mean, double shape, double scale)
        => GammaPdf(argument + (shape * scale) - mean, shape, scale);

    /// <summary>
    /// This function computes the probability density p(x) at x for a
    /// Gamma distribution with specific shape and scale parameter,
    /// using the formula:
    /// p(x) dx = {1 \over \Gamma(shape) scale^shape} x^{shape-1} e^{-x/scale} dx.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>The pdf p(x) for a Gamma distribution.</returns>
    public static double GammaPdf(double argument, double shape, double scale)
    {
        if (argument < 0.0)
        {
            return 0.0;
        }

        if (argument == 0.0)
        {
            return shape == 1 ? 1.0 / scale : 0.0;
        }

        if (shape == 1)
        {
            return Math.Exp(-argument / scale) / scale;
        }

        double lngamma = SpecialFunctions.LogarithmicGammaFunction(shape);
        return Math.Exp(
            ((shape - 1.0) * Math.Log(argument / scale)) -
            (argument / scale) - lngamma) / scale;
    }

    /// <summary>
    /// This function computes the probability density p(x) at x for a
    /// Gamma distribution with specified shape and scale parameter,
    /// using the formula:
    /// p(x) dx = {1 \over \Gamma(shape) theta^shape} x^{shape-1} e^{-x/scale} dx.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>The pdf p(x) for a Gamma distribution.</returns>
    public static double GammaCdf(double argument, double shape, double scale)
        => argument <= 0.0 ? 0.0 : SpecialFunctions.IncompleteGammaIntegral(shape, argument / scale);

    /// <summary>
    /// This function computes the cumulative distribution function for a
    /// Gamma distribution with with specified mean, shape, and scale parameter.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>The CDF for a Gamma distribution.</returns>
    public static double GammaCdf(
        double argument, double mean, double shape, double scale)
        => GammaCdf(argument + (shape * scale) - mean, shape, scale);

    /// <summary>
    /// Calculates the probability for a Gamma distribution that the
    /// random variable X takes on a value between the
    /// specified lower and upper limit.
    /// </summary>
    /// <param name="lowerLimit">Lower limit.</param>
    /// <param name="upperLimit">Upper limit.</param>
    /// <param name="mean">Mean of the distribution.</param>
    /// <param name="shape">Shape parameter of the distribution.</param>
    /// <param name="scale">Scale parameter of the distribution.</param>
    /// <returns>The calculated probability.</returns>
    public static double GammaProbability(
        double lowerLimit, double upperLimit, double mean, double shape, double scale)
        => GammaCdf(upperLimit, mean, shape, scale) - GammaCdf(lowerLimit, mean, shape, scale);

    /// <summary>
    /// This function computes the probability density p(x) at x for a
    /// generalized Gamma distribution with specific mean, standard deviation sigma,
    /// and skewness gamma1 using the formula:
    ///           { GammaPdf(x=x+k*theta-mean;shape(k)=4/gamma1^2;scale(theta)=sigma*gamma1/2) for gamma1 &lt; -10^-5
    /// p(x) dx = { NormalPdf(x,mean, sigma)                                                   for |gamma1| &lt;= -10^-5
    ///           { GammaPdf(x=mean-x+k*theta;shape(k)=4/gamma1^2;scale(theta)=sigma*gamma1/2) for gamma1 &gt; 10^-5.
    /// </summary>
    /// <param name="argument">Function argument.</param>
    /// <param name="mean">The mean of the distribution..</param>
    /// <param name="sigma">The standard deviation sigma.</param>
    /// <param name="gamma1">The skewness gamma1.</param>
    /// <returns>The probability density function p(x) at x for a
    /// generalized Gamma distribution.</returns>
    public static double GeneralizedGammaPdf(
        double argument, double mean, double sigma, double gamma1)
    {
        double k, theta, shiftedArgument;
        if (gamma1 < -1.0e-5)
        {
            k = 4.0 / (gamma1 * gamma1);
            theta = -sigma * gamma1 * 0.5;
            shiftedArgument = argument + (k * theta) - mean;
            return GammaPdf(shiftedArgument, k, theta);
        }

        if (gamma1 <= 1.0e-5)
        {
            return NormalPdf(argument, mean, sigma);
        }

        k = 4.0 / (gamma1 * gamma1);
        theta = sigma * gamma1 * 0.5;
        shiftedArgument = mean - argument + (k * theta);
        return GammaPdf(shiftedArgument, k, theta);
    }
}