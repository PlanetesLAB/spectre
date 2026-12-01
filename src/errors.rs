pub mod radio {
    use thiserror::Error;

    #[derive(Debug, Error, PartialEq)]
    pub enum BeamError {
        #[error("Can only specify one of {{major, minor, pa}} and {{area}}.")]
        ExclusiveParameterConflict,

        #[error("Area unit should be equivalent to steradian (solid angle).")]
        InvalidAreaUnit,

        #[error("Missing parameter.")]
        MissingParameter,

        #[error("Minor axis greater than major axis")]
        MinorGreaterThanMajor,
    }
}
