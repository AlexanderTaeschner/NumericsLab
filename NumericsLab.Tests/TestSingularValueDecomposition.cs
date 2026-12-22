using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class TestSingularValueDecomposition
{
    //private static readonly double[,] matrixA = new double[2, 2] { { 4, 4 }, { -3, 3 } };
    private static readonly double[,] matrixA = new double[3, 2] { { 1, 2.0 }, { 1, 3.0 }, { 1.0, 4.0 } };

    [Fact]
    public void TestMethod1()
    {
        SingularValueDecomposition singularValueDecomposition =
            new SingularValueDecomposition(matrixA);
    }
}
