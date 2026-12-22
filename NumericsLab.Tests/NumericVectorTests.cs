using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class NumericVectorTests
{
    [Fact]
    public void NumericVectorTest()
    {
        NumericVector<double> vector = new([1.0, 2.0, 3.0]);
        Assert.Equal(3, vector.Dimensions);
        Assert.Equal(1.0, vector[0]);
        Assert.Equal(2.0, vector[1]);
        Assert.Equal(3.0, vector[2]);
    }

    [Fact]
    public void NumericVectorAddTest()
    {
        NumericVector<double> vector1 = new([1.0, 2.0, 3.0]);
        NumericVector<double> vector2 = new([4.0, 5.0, 6.0]);
        NumericVector<double> result = vector1 + vector2;
        Assert.Equal(3, result.Dimensions);
        Assert.Equal(5.0, result[0]);
        Assert.Equal(7.0, result[1]);
        Assert.Equal(9.0, result[2]);
    }

    [Fact]
    public void NumericVectorDotProductTest()
    {
        NumericVector<double> vector1 = new([1.0, 2.0, 3.0]);
        NumericVector<double> vector2 = new([4.0, 5.0, 6.0]);
        double dotProduct = vector1.DotProduct(vector2);
        Assert.Equal(32.0, dotProduct);
    }

    [Fact]
    public void NumericVectorScalarMultiplicationTest()
    {
        NumericVector<double> vector = new([1.0, 2.0, 3.0]);
        double scalar = 2.0;
        NumericVector<double> result = vector * scalar;
        Assert.Equal(3, result.Dimensions);
        Assert.Equal(2.0, result[0]);
        Assert.Equal(4.0, result[1]);
        Assert.Equal(6.0, result[2]);
    }

    [Fact]
    public void NumericVectorScalarMultiplicationTest2()
    {
        NumericVector<double> vector = new([1.0, 2.0, 3.0]);
        double scalar = 2.0;
        NumericVector<double> result = scalar * vector;
        Assert.Equal(3, result.Dimensions);
        Assert.Equal(2.0, result[0]);
        Assert.Equal(4.0, result[1]);
        Assert.Equal(6.0, result[2]);
    }

    [Fact]
    public void NumericVectorScalarDivisionTest()
    {
        NumericVector<double> vector = new([2.0, 4.0, 6.0]);
        double scalar = 2.0;
        NumericVector<double> result = vector / scalar;
        Assert.Equal(3, result.Dimensions);
        Assert.Equal(1.0, result[0]);
        Assert.Equal(2.0, result[1]);
        Assert.Equal(3.0, result[2]);
    }
}
