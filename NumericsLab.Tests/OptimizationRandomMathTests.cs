using NumericsLab.Optimization;
using NumericsLab.Random;
using Xunit;

namespace NumericsLab.Tests;

public class OptimizationRandomMathTests
{
    [Fact]
    public void GoldenSectionSearchMinimizesQuadratic()
    {
        double result = GoldenSectionSearch.Minimize(x => (x - 2.0) * (x - 2.0), 0.0, 2.0, 4.0);

        Assert.Equal(2.0, result, 6);
    }

    [Fact]
    public void GoldenSectionSearchMaximizesNegativeQuadratic()
    {
        double result = GoldenSectionSearch.Maximize(x => -(x - 1.0) * (x - 1.0), 0.0, 1.0, 2.0);

        Assert.Equal(1.0, result, 6);
    }

    [Fact]
    public void GoldenSectionSearchRejectsInvalidBrackets()
    {
        Assert.Throws<ArgumentException>(() =>
            GoldenSectionSearch.Minimize(x => x * x, 0.0, 1.0, 2.0));
        Assert.Throws<ArgumentException>(() =>
            GoldenSectionSearch.Maximize(x => -(x * x), 0.0, 1.0, 2.0));
    }

    [Fact]
    public void RandomNumbersUniformMethodsStayInExpectedRanges()
    {
        RandomNumbers random = new();

        for (int i = 0; i < 100; i++)
        {
            double uniform = random.UniformNumber();
            double positive = random.UniformPositiveNumber();

            Assert.True(uniform >= 0.0 && uniform < 1.0);
            Assert.True(positive > 0.0 && positive < 1.0);
        }
    }

    [Fact]
    public void RandomNumbersGaussianAndGammaProduceFiniteValues()
    {
        RandomNumbers random = new();

        for (int i = 0; i < 20; i++)
        {
            Assert.True(double.IsFinite(random.GaussianNumber(10.0, 2.0)));
            Assert.True(double.IsFinite(random.GammaNumber(2.0, 1.5)));
            Assert.True(double.IsFinite(random.GammaNumber(12.0, 2.0, 0.5)));
        }
    }

    [Fact]
    public void MathExtensionSqrReturnsSquare()
    {
        Assert.Equal(25.0, Math.Sqr(-5.0));
        Assert.Equal(0.0, Math.Sqr(0.0));
    }
}
