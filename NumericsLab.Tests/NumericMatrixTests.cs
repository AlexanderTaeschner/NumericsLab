using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class NumericMatrixTests
{
    [Fact]
    public void NumericMatrixTest()
    {
        NumericMatrix<double> matrix = new(2, 3);
        matrix[0, 0] = 1.0;
        matrix[0, 1] = 2.0;
        matrix[0, 2] = 3.0;
        matrix[1, 0] = 4.0;
        matrix[1, 1] = 5.0;
        matrix[1, 2] = 6.0;
        Assert.Equal(2, matrix.NumberOfRows);
        Assert.Equal(3, matrix.NumberOfColumns);
        Assert.Equal(1.0, matrix[0, 0]);
        Assert.Equal(2.0, matrix[0, 1]);
        Assert.Equal(3.0, matrix[0, 2]);
        Assert.Equal(4.0, matrix[1, 0]);
        Assert.Equal(5.0, matrix[1, 1]);
        Assert.Equal(6.0, matrix[1, 2]);
    }

    [Fact]
    public void GetColumnTest()
    {
        NumericMatrix<double> matrix = new(2, 3);
        matrix[0, 0] = 1.0;
        matrix[0, 1] = 2.0;
        matrix[0, 2] = 3.0;
        matrix[1, 0] = 4.0;
        matrix[1, 1] = 5.0;
        matrix[1, 2] = 6.0;
        ReadOnlyNumericVector<double> column0 = matrix.GetColumn(0);
        Assert.Equal(2, column0.Dimensions);
        Assert.Equal(1.0, column0[0]);
        Assert.Equal(4.0, column0[1]);
        ReadOnlyNumericVector<double> column1 = matrix.GetColumn(1);
        Assert.Equal(2, column1.Dimensions);
        Assert.Equal(2.0, column1[0]);
        Assert.Equal(5.0, column1[1]);
        ReadOnlyNumericVector<double> column2 = matrix.GetColumn(2);
        Assert.Equal(2, column2.Dimensions);
        Assert.Equal(3.0, column2[0]);
        Assert.Equal(6.0, column2[1]);
    }
}
