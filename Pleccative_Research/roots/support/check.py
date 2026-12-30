"""Run the finite checks and verify all stored brackets. No third-party imports."""
import paths,ratio,sparse,examples

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Please run without -O')
    paths.main()
    ratio.main()
    sparse.main()
    examples.verify()
    print('All finite tests passed.')
