using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class LinearEquationSolverTests
{
    [Fact]
    public void TrySolveSolvesTwoDimensionalSystem()
    {
        NumericMatrix<double> matrix = new(2, 2);
        matrix[0, 0] = 3.0;
        matrix[0, 1] = 1.0;
        matrix[1, 0] = 1.0;
        matrix[1, 1] = 2.0;
        NumericVector<double> rightHandSide = new([9.0, 8.0]);

        bool success = LinearEquationSolver.TrySolve(matrix, rightHandSide, out ReadOnlyNumericVector<double> result);

        Assert.True(success);
        Assert.Equal(2.0, result[0], 12);
        Assert.Equal(3.0, result[1], 12);
    }

    [Fact]
    public void TrySolveRejectsSingularMatrix()
    {
        NumericMatrix<double> matrix = new(2, 2);
        matrix[0, 0] = 1.0;
        matrix[0, 1] = 2.0;
        matrix[1, 0] = 2.0;
        matrix[1, 1] = 4.0;
        NumericVector<double> rightHandSide = new([3.0, 6.0]);

        bool success = LinearEquationSolver.TrySolve(matrix, rightHandSide, out ReadOnlyNumericVector<double> result);

        Assert.False(success);
        Assert.Equal(3.0, result[0]);
        Assert.Equal(6.0, result[1]);
    }
}
