#![allow(clippy::excessive_precision)]

use sage_core::{mass::Tolerance, spectrum::Representation};

use super::{MzMLError, MzMLReader};

#[tokio::test]
async fn reads_fragment_charge_binary_array() -> Result<(), MzMLError> {
    let input = r#"
    <mzML><run><spectrumList count="1">
      <spectrum id="scan=charges">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="3">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000516"/>
            <cvParam accession="MS:1000519"/>
            <cvParam accession="MS:1000576"/>
            <binary>AgAAAAAAAAADAAAA</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;

    let spectra = MzMLReader::with_file_id(2).parse(input.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    assert_eq!(spectra[0].mz, [400.0, 500.0, 600.0]);
    assert_eq!(spectra[0].intensity, [10.0, 20.0, 30.0]);
    assert_eq!(spectra[0].fragment_charges, Some(vec![2, 0, 3]));
    Ok(())
}

#[tokio::test]
async fn accepts_padded_and_unpadded_base64_arrays() -> Result<(), MzMLError> {
    // base64 0.13 `decode` ignored padding; keep accepting both forms.
    let input = r#"
    <mzML><run><spectrumList count="2">
      <spectrum id="scan=padded">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="10"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUA=</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQ==</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="scan=unpadded">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="10"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQ</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;

    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;

    assert_eq!(spectra.len(), 2);
    for spectrum in &spectra {
        assert_eq!(spectrum.mz, [400.0]);
        assert_eq!(spectrum.intensity, [10.0]);
    }
    Ok(())
}

#[tokio::test]
async fn resolves_referenceable_param_groups_in_all_supported_scopes() -> Result<(), MzMLError> {
    let input = r#"
    <mzML>
      <referenceableParamGroupList count="5">
        <referenceableParamGroup id="spectrum-params">
          <cvParam accession="MS:1000511" value="2"/>
          <cvParam accession="MS:1000127"/>
          <cvParam accession="MS:1000285" value="100"/>
        </referenceableParamGroup>
        <referenceableParamGroup id="scan-params">
          <cvParam accession="MS:1000016" value="120" unitAccession="UO:0000010"/>
          <cvParam accession="MS:1000927" value="8.5"/>
        </referenceableParamGroup>
        <referenceableParamGroup id="precursor-params">
          <cvParam accession="MS:1000827" value="500.2"/>
          <cvParam accession="MS:1000828" value="1.0"/>
          <cvParam accession="MS:1000829" value="1.5"/>
        </referenceableParamGroup>
        <referenceableParamGroup id="ion-params">
          <cvParam accession="MS:1000744" value="500.1"/>
          <cvParam accession="MS:1000041" value="3"/>
          <cvParam accession="MS:1002815" value="1.2"/>
        </referenceableParamGroup>
        <referenceableParamGroup id="mz-array-params">
          <cvParam accession="MS:1000514"/>
          <cvParam accession="MS:1000523"/>
          <cvParam accession="MS:1000576"/>
        </referenceableParamGroup>
      </referenceableParamGroupList>
      <run><spectrumList count="1">
        <spectrum id="scan=1">
          <referenceableParamGroupRef ref="spectrum-params"/>
          <scanList count="1"><scan>
            <referenceableParamGroupRef ref="scan-params"/>
          </scan></scanList>
          <precursorList count="1"><precursor>
            <referenceableParamGroupRef ref="precursor-params"/>
            <selectedIonList count="1"><selectedIon>
              <referenceableParamGroupRef ref="ion-params"/>
            </selectedIon></selectedIonList>
          </precursor></precursorList>
          <binaryDataArrayList count="2"><binaryDataArray>
            <referenceableParamGroupRef ref="mz-array-params"/>
            <binary>AAAAAAAAWUAAAAAAAEBZQA==</binary>
          </binaryDataArray><binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEE=</binary>
          </binaryDataArray></binaryDataArrayList>
        </spectrum>
      </spectrumList></run>
    </mzML>
    "#;

    let spectra = MzMLReader::with_file_id(4).parse(input.as_bytes()).await?;
    assert_eq!(spectra.len(), 1);
    let spectrum = &spectra[0];
    assert_eq!(spectrum.file_id, 4);
    assert_eq!(spectrum.ms_level, 2);
    assert_eq!(
        spectrum.representation,
        sage_core::spectrum::Representation::Centroid
    );
    assert_eq!(spectrum.scan_start_time, 2.0);
    assert_eq!(spectrum.ion_injection_time, 8.5);
    assert_eq!(spectrum.mz, vec![100.0, 101.0]);
    assert_eq!(spectrum.precursors.len(), 1);
    assert_eq!(spectrum.precursors[0].mz, 500.1);
    assert_eq!(spectrum.precursors[0].charge, Some(3));
    assert_eq!(spectrum.precursors[0].inverse_ion_mobility, Some(1.2));
    // Offsets -1.0/+1.5 around the target 500.2, kept relative to the
    // selected 500.1.
    let Some(sage_core::mass::Tolerance::Da(lo, hi)) = spectrum.precursors[0].isolation_window
    else {
        panic!("{:?}", spectrum.precursors[0].isolation_window)
    };
    assert!(
        (lo + 0.9).abs() < 1e-4 && (hi - 1.6).abs() < 1e-4,
        "{lo} {hi}"
    );
    Ok(())
}

#[tokio::test]
async fn parse_spectrum_issue_78() -> Result<(), MzMLError> {
    let s = r#"
        <spectrum id="spectrum=2442" index="286" defaultArrayLength="102" dataProcessingRef="dp_sp_1">
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" />
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2" />
            <cvParam cvRef="MS" accession="MS:1000294" name="mass spectrum" />
            <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" />
            <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="638.352905273437955"/>
            <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="113.885513305664006"/>
            <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="793.395202636718977"/>
            <cvParam cvRef="MS" accession="MS:1000528" name="lowest observed m/z" value="147.290603637695"/>
            <cvParam cvRef="MS" accession="MS:1000527" name="highest observed m/z" value="769.255798339843977"/>
            <userParam name="filter string" type="xsd:string" value="ITMS + c NSI d w Full ms2 457.72@cid35.00 [115.00-930.00]"/>
            <userParam name="preset scan configuration" type="xsd:string" value="2"/>
            <scanList count="1">
                <cvParam cvRef="MS" accession="MS:1000795" name="no combination" />
                <scan >
                    <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1503.96166992188" unitAccession="UO:0000010" unitName="second" unitCvRef="UO" />
                    <userParam name="[Thermo Trailer Extra]Monoisotopic M/Z:" type="xsd:double" value="457.723968505858977"/>
                    <scanWindowList count="1">
                        <scanWindow>
                            <cvParam cvRef="MS" accession="MS:1000501" name="scan window lower limit" value="115" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000500" name="scan window upper limit" value="930" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        </scanWindow>
                    </scanWindowList>
                </scan>
            </scanList>
            <precursorList count="1">
                <precursor>
                    <isolationWindow>
                        <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1.5" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    </isolationWindow>
                    <selectedIonList count="1">
                        <selectedIon>
                            <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2" />
                            <cvParam cvRef="MS" accession="MS:1002815" name="inverse reduced ion mobility" value="1.078628" unitAccession="MS:1002814" unitName="volt-second per square centimeter"/>
                        </selectedIon>
                    </selectedIonList>
                    <activation>
                        <cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" />
                        <cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="35.0"/>
                    </activation>
                </precursor>
            </precursorList>
            <binaryDataArrayList count="2">
                <binaryDataArray encodedLength="1088">
                    <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" />
                    <cvParam cvRef="MS" accession="MS:1000576" name="no compression" />
                    <binary>AAAAoExpYkAAAACA3MpkQAAAAACph2VAAAAAAE4wZkAAAACAlMdmQAAAAECZAmdAAAAAwP9jaEAAAADgj4ZoQAAAAGC7HWlAAAAAAOXFaUAAAADg+4dqQAAAAMC1pmpAAAAA4IGFa0AAAACAaUZsQAAAACBzYW1AAAAAANCjbUAAAACAQ6duQAAAAIDsxG5AAAAAQKIlb0AAAACA5z9vQAAAAIDuw29AAAAAAJQicEAAAAAg9UZwQAAAAKCeVHBAAAAAIInEcEAAAACAcs5wQAAAAOA6BHFAAAAAADoOcUAAAAAgfcRxQAAAAOA68nFAAAAAoPExckAAAADATKVyQAAAAMC10nJAAAAAwBJHc0AAAAAA7FNzQAAAAIAYkXNAAAAAgJzRc0AAAABgE2R0QAAAAMCrc3RAAAAAgE+zdEAAAAAAhMR0QAAAAIC64XRAAAAA4Cf/dEAAAADgy3B1QAAAAMCVgnVAAAAAoDugdUAAAACAX/Z1QAAAAAAAB3ZAAAAAgO4XdkAAAABAqEJ2QAAAAIDp8nZAAAAAIAgRd0AAAACggzR3QAAAAODwT3dAAAAAIHJsd0AAAAAA4YJ3QAAAAGC91ndAAAAAAL3id0AAAADg0xZ4QAAAAOA5NXhAAAAAYDaPeEAAAACgK7p4QAAAACCm0XhAAAAA4GHkeEAAAADgyPJ4QAAAAOB5/3hAAAAAoFtNeUAAAADA8H15QAAAAGAHtXlAAAAAoD7HeUAAAAAAEtR5QAAAAGCx5XlAAAAA4NEJekAAAAAgtVN6QAAAACDCX3pAAAAAIAqmekAAAACg4OR6QAAAAGDymnxAAAAAICV/fUAAAAAgd6Z9QAAAAKDYA4BAAAAAoCoVgEAAAACA/kOAQAAAAKCpYoBAAAAA4MycgEAAAADA3DyBQAAAAKCbrIFAAAAAoPC6gUAAAADgV22CQAAAACABY4NAAAAAQE+qg0AAAADA0vKDQAAAAEDz+oNAAAAAoIxrhEAAAADg6euEQAAAAIAuDIVAAAAAoOwjhUAAAACgZUuFQAAAAADdm4VAAAAAoCzrh0AAAABgYvWHQAAAAOALCohA</binary>
                </binaryDataArray>
                <binaryDataArray encodedLength="544">
                    <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitAccession="MS:1000131" unitName="number of detector counts" unitCvRef="MS"/>
                    <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" />
                    <cvParam cvRef="MS" accession="MS:1000576" name="no compression" />
                    <binary>3FlbQDg/ZUB8w3FAV2fMQMiOnkCXfP4/T2I2QC6qskAnhOZA/NU2QCc2QEAI1UhAQcAbQRrziUBmHq5AXutSQWZDbkAZGWdAzt6lQYNptUDSFDNBoY4IQAYaQEDeT7Q/16HGP9GtXUCITrQ/Rxu0Pzhc6j9mpjZAX1X8P7tPQ0AqxS5BZTzZPye+m0B7Sa5AfPsPQRr/W0CYwBRBwDh3QMAmtD/nq6E/bJHGPxJ9UUDsy/dAoCYMQRM2a0BkAR9Boo5pQMV0VEArYu5A4kaMQAyTI0BQPRJAML3TQCKVCED85+tArObGP1BVP0EtJuVAdyKAQFjctkFQa2NBixMTQXyyjUFX8eo/IHelQTdFcEFo1zZAhagsQAO53EBIugRB0M+gQfhBgkH0MsJAbGlIQZXg+EHe6CZBsbA2QHMHOECtW6BAjE2oQUpZckBasZ1AtKl3QEZYIUHkip1AQX7TQPqF60GNuaE/USk2QGLF40Im65ZAmXqlQBGuSUC70KBAAneMQeK3aEB87MVA5NigQE/Wb0BO475A</binary>
                </binaryDataArray>
            </binaryDataArrayList>
        </spectrum>
        "#;
    let mut spectra = MzMLReader::with_file_id(0).parse(s.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    let s = spectra.pop().unwrap();

    assert_eq!(s.id, "spectrum=2442");
    assert_eq!(s.ms_level, 2);
    assert_eq!(s.representation, Representation::Centroid);
    assert_eq!(s.precursors.len(), 1);
    assert_eq!(s.precursors[0].charge, Some(2));
    assert!((s.precursors[0].mz - 457.723968) < 0.0001);
    assert!(match s.precursors[0].inverse_ion_mobility {
        Some(x) => (x - 1.0786) < 0.0001,
        None => false,
    });
    assert_eq!(
        s.precursors[0].isolation_window,
        Some(Tolerance::Da(-1.5, 0.75))
    );
    assert!((s.scan_start_time - 25.066).abs() < 0.0001);
    assert_eq!(s.ion_injection_time, 0.0);
    assert_eq!(s.intensity.len(), s.mz.len());
    Ok(())
}

#[tokio::test]
async fn parse_spectrum_issue_117() -> Result<(), MzMLError> {
    // The issue was that some converters write the ion mobility as part of the selected ion (as in the last test)
    // and some write it as part of the scan, as in this test. This test checks that it can be read
    // fom the scan section.
    let s = r#"
        <spectrum id="spectrum=8678309" index="8678309" defaultArrayLength="102" dataProcessingRef="dp_sp_1">
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" />
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2" />
            <cvParam cvRef="MS" accession="MS:1000294" name="mass spectrum" />
            <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" />
            <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="638.352905273437955"/>
            <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="113.885513305664006"/>
            <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="793.395202636718977"/>
            <userParam name="filter string" type="xsd:string" value="ITMS + c NSI d w Full ms2 457.72@cid35.00 [115.00-930.00]"/>
            <scanList count="1">
                <cvParam cvRef="MS" accession="MS:1000795" name="no combination" />
                <scan >
                    <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1503.96166992188" unitAccession="UO:0000010" unitName="second" unitCvRef="UO" />
                    <cvParam cvRef="MS" accession="MS:1002815" name="inverse reduced ion mobility" value="1.078628" unitAccession="MS:1002814" unitName="volt-second per square centimeter"/>
                    <userParam name="[Thermo Trailer Extra]Monoisotopic M/Z:" type="xsd:double" value="457.723968505858977"/>
                    <scanWindowList count="1">
                        <scanWindow>
                            <cvParam cvRef="MS" accession="MS:1000501" name="scan window lower limit" value="115" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000500" name="scan window upper limit" value="930" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        </scanWindow>
                    </scanWindowList>
                </scan>
            </scanList>
            <precursorList count="1">
                <precursor>
                    <isolationWindow>
                        <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1.5" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    </isolationWindow>
                    <selectedIonList count="1">
                        <selectedIon>
                            <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2" />
                        </selectedIon>
                    </selectedIonList>
                    <activation>
                        <cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" />
                        <cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="35.0"/>
                    </activation>
                </precursor>
            </precursorList>
            <binaryDataArrayList count="2">
                <binaryDataArray encodedLength="1088">
                    <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" />
                    <cvParam cvRef="MS" accession="MS:1000576" name="no compression" />
                    <binary>AAAAoExpYkAAAACA3MpkQAAAAACph2VAAAAAAE4wZkAAAACAlMdmQAAAAECZAmdAAAAAwP9jaEAAAADgj4ZoQAAAAGC7HWlAAAAAAOXFaUAAAADg+4dqQAAAAMC1pmpAAAAA4IGFa0AAAACAaUZsQAAAACBzYW1AAAAAANCjbUAAAACAQ6duQAAAAIDsxG5AAAAAQKIlb0AAAACA5z9vQAAAAIDuw29AAAAAAJQicEAAAAAg9UZwQAAAAKCeVHBAAAAAIInEcEAAAACAcs5wQAAAAOA6BHFAAAAAADoOcUAAAAAgfcRxQAAAAOA68nFAAAAAoPExckAAAADATKVyQAAAAMC10nJAAAAAwBJHc0AAAAAA7FNzQAAAAIAYkXNAAAAAgJzRc0AAAABgE2R0QAAAAMCrc3RAAAAAgE+zdEAAAAAAhMR0QAAAAIC64XRAAAAA4Cf/dEAAAADgy3B1QAAAAMCVgnVAAAAAoDugdUAAAACAX/Z1QAAAAAAAB3ZAAAAAgO4XdkAAAABAqEJ2QAAAAIDp8nZAAAAAIAgRd0AAAACggzR3QAAAAODwT3dAAAAAIHJsd0AAAAAA4YJ3QAAAAGC91ndAAAAAAL3id0AAAADg0xZ4QAAAAOA5NXhAAAAAYDaPeEAAAACgK7p4QAAAACCm0XhAAAAA4GHkeEAAAADgyPJ4QAAAAOB5/3hAAAAAoFtNeUAAAADA8H15QAAAAGAHtXlAAAAAoD7HeUAAAAAAEtR5QAAAAGCx5XlAAAAA4NEJekAAAAAgtVN6QAAAACDCX3pAAAAAIAqmekAAAACg4OR6QAAAAGDymnxAAAAAICV/fUAAAAAgd6Z9QAAAAKDYA4BAAAAAoCoVgEAAAACA/kOAQAAAAKCpYoBAAAAA4MycgEAAAADA3DyBQAAAAKCbrIFAAAAAoPC6gUAAAADgV22CQAAAACABY4NAAAAAQE+qg0AAAADA0vKDQAAAAEDz+oNAAAAAoIxrhEAAAADg6euEQAAAAIAuDIVAAAAAoOwjhUAAAACgZUuFQAAAAADdm4VAAAAAoCzrh0AAAABgYvWHQAAAAOALCohA</binary>
                </binaryDataArray>
                <binaryDataArray encodedLength="544">
                    <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitAccession="MS:1000131" unitName="number of detector counts" unitCvRef="MS"/>
                    <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" />
                    <cvParam cvRef="MS" accession="MS:1000576" name="no compression" />
                    <binary>3FlbQDg/ZUB8w3FAV2fMQMiOnkCXfP4/T2I2QC6qskAnhOZA/NU2QCc2QEAI1UhAQcAbQRrziUBmHq5AXutSQWZDbkAZGWdAzt6lQYNptUDSFDNBoY4IQAYaQEDeT7Q/16HGP9GtXUCITrQ/Rxu0Pzhc6j9mpjZAX1X8P7tPQ0AqxS5BZTzZPye+m0B7Sa5AfPsPQRr/W0CYwBRBwDh3QMAmtD/nq6E/bJHGPxJ9UUDsy/dAoCYMQRM2a0BkAR9Boo5pQMV0VEArYu5A4kaMQAyTI0BQPRJAML3TQCKVCED85+tArObGP1BVP0EtJuVAdyKAQFjctkFQa2NBixMTQXyyjUFX8eo/IHelQTdFcEFo1zZAhagsQAO53EBIugRB0M+gQfhBgkH0MsJAbGlIQZXg+EHe6CZBsbA2QHMHOECtW6BAjE2oQUpZckBasZ1AtKl3QEZYIUHkip1AQX7TQPqF60GNuaE/USk2QGLF40Im65ZAmXqlQBGuSUC70KBAAneMQeK3aEB87MVA5NigQE/Wb0BO475A</binary>
                </binaryDataArray>
            </binaryDataArrayList>
        </spectrum>
        "#;
    let mut spectra = MzMLReader::with_file_id(0).parse(s.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    let s = spectra.pop().unwrap();
    assert!(match s.precursors[0].inverse_ion_mobility {
        Some(x) => (x - 1.0786) < 0.0001,
        None => false,
    });

    // The rest of these assertions just make sure the integrity of the spectrum is maintained
    assert_eq!(s.id, "spectrum=8678309");
    assert_eq!(s.ms_level, 2);
    assert_eq!(s.representation, Representation::Centroid);
    assert_eq!(s.precursors.len(), 1);
    assert_eq!(s.precursors[0].charge, Some(2));
    assert!((s.precursors[0].mz - 457.723968) < 0.0001);
    assert_eq!(
        s.precursors[0].isolation_window,
        Some(Tolerance::Da(-1.5, 0.75))
    );
    assert!((s.scan_start_time - 25.066).abs() < 0.0001);
    assert_eq!(s.ion_injection_time, 0.0);
    assert_eq!(s.intensity.len(), s.mz.len());
    Ok(())
}

#[tokio::test]
async fn parse_spectrum_issue_210() -> Result<(), MzMLError> {
    // Handle cases where both isolation window target m/z is set and different than selected ion m/z
    let s = r#"
        <spectrum id="spectrum=8678309" index="8678309" defaultArrayLength="102" dataProcessingRef="dp_sp_1">
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" />
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2" />
            <precursorList count="1">
                <precursor>
                    <isolationWindow>
                        <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="457.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1.5" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    </isolationWindow>
                    <selectedIonList count="1">
                        <selectedIon>
                            <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2" />
                        </selectedIon>
                    </selectedIonList>
                </precursor>
            </precursorList>
        </spectrum>
        "#;
    let mut spectra = MzMLReader::with_file_id(0).parse(s.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    let s = spectra.pop().unwrap();
    assert!((s.precursors[0].mz - 457.723968) < 0.0001);
    // Offsets -1.5/+0.75 around the target 457.75, kept relative to the
    // selected 457.723968: 0.026 further up, 0.026 less far down.
    let Some(Tolerance::Da(lo, hi)) = s.precursors[0].isolation_window else {
        panic!("{:?}", s.precursors[0].isolation_window)
    };
    assert!(
        (lo + 1.473968).abs() < 1e-4 && (hi - 0.776032).abs() < 1e-4,
        "{lo} {hi}"
    );

    // Check different ordering of fields in mzML
    let s = r#"
        <spectrum id="spectrum=8678309" index="8678309" defaultArrayLength="102" dataProcessingRef="dp_sp_1">
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" />
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2" />
            <precursorList count="1">
                <precursor>
                    <selectedIonList count="1">
                        <selectedIon>
                            <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="457.723968505859" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                            <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2" />
                        </selectedIon>
                    </selectedIonList>
                    <isolationWindow>
                        <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="457.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1.5" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    </isolationWindow>
                </precursor>
            </precursorList>
        </spectrum>
        "#;
    let mut spectra = MzMLReader::with_file_id(0).parse(s.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    let s = spectra.pop().unwrap();
    assert!((s.precursors[0].mz - 457.723968) < 0.0001);
    // The same window whichever element comes first.
    let Some(Tolerance::Da(lo, hi)) = s.precursors[0].isolation_window else {
        panic!("{:?}", s.precursors[0].isolation_window)
    };
    assert!(
        (lo + 1.473968).abs() < 1e-4 && (hi - 0.776032).abs() < 1e-4,
        "{lo} {hi}"
    );

    // Check fallback keeping iso window m/z of fields in mzML
    let s = r#"
        <spectrum id="spectrum=8678309" index="8678309" defaultArrayLength="102" dataProcessingRef="dp_sp_1">
            <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" />
            <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2" />
            <precursorList count="1">
                <precursor>
                    <isolationWindow>
                        <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="457.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1.5" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                        <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.75" unitAccession="MS:1000040" unitName="m/z" unitCvRef="MS" />
                    </isolationWindow>
                    <selectedIonList count="1">
                        <selectedIon>
                            <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2" />
                        </selectedIon>
                    </selectedIonList>
                </precursor>
            </precursorList>
        </spectrum>
        "#;
    let mut spectra = MzMLReader::with_file_id(0).parse(s.as_bytes()).await?;

    assert_eq!(spectra.len(), 1);
    let s = spectra.pop().unwrap();
    assert!((s.precursors[0].mz - 457.75) < 0.0001);
    assert_eq!(
        s.precursors[0].isolation_window,
        Some(Tolerance::Da(-1.5, 0.75))
    );
    Ok(())
}

#[tokio::test]
async fn unknown_array_after_empty_array_is_not_decoded_as_the_previous_kind(
) -> Result<(), MzMLError> {
    let input = r#"
    <mzML><run><spectrumList count="1">
      <spectrum id="scan=1">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="3">
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary></binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1002893"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>zcxMP2ZmZj8AAIA/</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;

    // Read as m/z, the unknown array would match the intensities in length
    // and pass; left undecoded, the m/z array is empty and the spectrum is
    // rejected for its unequal arrays.
    let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
    assert!(
        matches!(result, Err(MzMLError::ArrayLengths(ref id)) if id == "scan=1"),
        "{result:?}"
    );
    Ok(())
}

#[tokio::test]
async fn precursor_state_does_not_carry_into_the_next_precursor() -> Result<(), MzMLError> {
    let input = r#"
    <mzML><run><spectrumList count="4">
      <spectrum id="scan=1">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000285" value="60"/>
        <precursorList count="1">
          <precursor spectrumRef="scan=0">
            <isolationWindow>
              <cvParam accession="MS:1000827" value="400.0"/>
              <cvParam accession="MS:1000828" value="1.0"/>
              <cvParam accession="MS:1000829" value="1.5"/>
            </isolationWindow>
          </precursor>
        </precursorList>
      </spectrum>
      <spectrum id="scan=2">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000285" value="60"/>
        <precursorList count="1">
          <precursor spectrumRef="scan=0">
            <selectedIonList count="1">
              <selectedIon>
                <cvParam accession="MS:1000041" value="3"/>
                <cvParam accession="MS:1002815" value="1.1"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
      </spectrum>
      <spectrum id="ms1">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000285" value="60"/>
        <scanList count="1">
          <scan>
            <cvParam accession="MS:1002815" value="0.7"/>
          </scan>
        </scanList>
      </spectrum>
      <spectrum id="scan=3">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000285" value="60"/>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam accession="MS:1000744" value="600.0"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;

    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;

    assert_eq!(spectra.len(), 4);
    assert_eq!(spectra[0].precursors.len(), 1);
    assert_eq!(
        spectra[0].precursors[0].isolation_window,
        Some(Tolerance::Da(-1.0, 1.5))
    );
    // A precursor without an m/z is dropped along with its charge,
    // spectrumRef, and mobility.
    assert!(spectra[1].precursors.is_empty());
    // Scan-level mobility of an MS1 spectrum stays with it.
    assert!(spectra[2].precursors.is_empty());
    let precursor = &spectra[3].precursors[0];
    assert_eq!(precursor.mz, 600.0);
    assert_eq!(precursor.isolation_window, None);
    assert_eq!(precursor.charge, None);
    assert_eq!(precursor.spectrum_ref, None);
    assert_eq!(precursor.inverse_ion_mobility, None);
    Ok(())
}

#[tokio::test]
async fn noise_array_does_not_carry_into_the_next_spectrum() -> Result<(), MzMLError> {
    let input = r#"
    <mzML><run><spectrumList count="2">
      <spectrum id="scan=1">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="3">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1002744"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAQAAAgEAAAKBA</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="scan=2">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;

    let mut reader = MzMLReader::with_file_id(0);
    reader.set_signal_to_noise(Some(2));
    let spectra = reader.parse(input.as_bytes()).await?;

    assert_eq!(spectra.len(), 2);
    // S/N only applies to MS2, which has no noise array of its own.
    assert_eq!(spectra[0].intensity, [10.0, 20.0, 30.0]);
    assert_eq!(spectra[1].intensity, [10.0, 20.0, 30.0]);
    Ok(())
}

#[tokio::test]
async fn reads_analyzer_and_activation_per_spectrum() -> Result<(), MzMLError> {
    use sage_core::spectrum::{Activation, MassAnalyzer};
    let spectrum = |id: &str, scan: &str, precursor: &str| {
        format!(
            r#"<spectrum id="{id}">
              <cvParam accession="MS:1000511" value="2"/>
              <cvParam accession="MS:1000127"/>
              <scanList count="1"><scan{scan}>
                <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
              </scan></scanList>
              <precursorList count="1"><precursor>
                <selectedIonList count="1"><selectedIon>
                  <cvParam accession="MS:1000744" value="500.0"/>
                  <cvParam accession="MS:1000041" value="2"/>
                </selectedIon></selectedIonList>
                <activation>{precursor}</activation>
              </precursor></precursorList>
            </spectrum>"#
        )
    };
    let body = [
        // Run default configuration (Orbitrap after a quadrupole), HCD.
        spectrum("scan=1", "", r#"<cvParam accession="MS:1000422"/>"#),
        // Scan names the ion-trap configuration; CID.
        spectrum(
            "scan=2",
            r#" instrumentConfigurationRef="IC2""#,
            r#"<cvParam accession="MS:1000133"/>"#,
        ),
        // ETD followed by supplemental HCD.
        spectrum(
            "scan=3",
            "",
            r#"<cvParam accession="MS:1000598"/><cvParam accession="MS:1002481"/>"#,
        ),
        // ETD followed by supplemental CID.
        spectrum(
            "scan=5",
            "",
            r#"<cvParam accession="MS:1000598"/><cvParam accession="MS:1000133"/>"#,
        ),
    ]
    .join("\n");
    // A Thermo filter string overrides the configuration and cvParams.
    let filtered = spectrum("scan=4", "", r#"<cvParam accession="MS:1000422"/>"#).replace(
        "<scan>",
        r#"<scan><cvParam accession="MS:1000512" value="ITMS + c NSI r d Full ms2 500.00@cid35.00 [140.00-1010.00]"/>"#,
    );
    let input = format!(
        r#"<mzML>
          <instrumentConfigurationList count="2">
            <instrumentConfiguration id="IC1"><componentList count="3">
              <analyzer order="2"><cvParam accession="MS:1000081"/></analyzer>
              <analyzer order="3"><cvParam accession="MS:1000484"/></analyzer>
            </componentList></instrumentConfiguration>
            <instrumentConfiguration id="IC2"><componentList count="1">
              <analyzer order="2"><cvParam accession="MS:1000264"/></analyzer>
            </componentList></instrumentConfiguration>
          </instrumentConfigurationList>
          <run defaultInstrumentConfigurationRef="IC1"><spectrumList count="5">
          {body}
          {filtered}
          </spectrumList></run></mzML>"#
    );

    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    let groups = spectra
        .iter()
        .map(|s| (s.acquisition.analyzer, s.acquisition.activation))
        .collect::<Vec<_>>();
    assert_eq!(
        groups,
        [
            (MassAnalyzer::Orbitrap, Activation::Hcd),
            (MassAnalyzer::IonTrap, Activation::Cid),
            (MassAnalyzer::Orbitrap, Activation::Ethcd),
            (MassAnalyzer::Orbitrap, Activation::Etcid),
            (MassAnalyzer::IonTrap, Activation::Cid),
        ]
    );
    Ok(())
}

/// Orbitrap Astral mzML from msconvert or ThermoRawFileParser describes the
/// Astral analyzer as MS:1003379 after a quadrupole. Without a filter string
/// the configuration must give the same group as the RAW `ASTMS` filter.
#[tokio::test]
async fn astral_analyzer_term_matches_the_thermo_filter() -> Result<(), MzMLError> {
    use sage_core::spectrum::{AcquisitionGroup, MassAnalyzer};
    let spectrum = |id: &str, filter: &str| {
        format!(
            r#"<spectrum id="{id}">
              <cvParam accession="MS:1000511" value="2"/>
              <cvParam accession="MS:1000127"/>
              <scanList count="1"><scan instrumentConfigurationRef="IC2">{filter}
                <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
              </scan></scanList>
              <precursorList count="1"><precursor>
                <selectedIonList count="1"><selectedIon>
                  <cvParam accession="MS:1000744" value="500.0"/>
                </selectedIon></selectedIonList>
                <activation><cvParam accession="MS:1000422"/></activation>
              </precursor></precursorList>
            </spectrum>"#
        )
    };
    let filter = "ASTMS + c NSI d Full ms2 500.00@hcd25.00 [150.00-2000.00]";
    let input = format!(
        r#"<mzML>
          <instrumentConfigurationList count="2">
            <instrumentConfiguration id="IC1"><componentList count="2">
              <analyzer order="2"><cvParam accession="MS:1000081"/></analyzer>
              <analyzer order="3"><cvParam accession="MS:1000484"/></analyzer>
            </componentList></instrumentConfiguration>
            <instrumentConfiguration id="IC2"><componentList count="2">
              <analyzer order="2"><cvParam accession="MS:1000081"/></analyzer>
              <analyzer order="3"><cvParam accession="MS:1003379"/></analyzer>
            </componentList></instrumentConfiguration>
          </instrumentConfigurationList>
          <run defaultInstrumentConfigurationRef="IC1"><spectrumList count="2">
          {}
          {}
          </spectrumList></run></mzML>"#,
        spectrum("scan=1", ""),
        spectrum(
            "scan=2",
            &format!(r#"<cvParam accession="MS:1000512" value="{filter}"/>"#)
        ),
    );
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    assert_eq!(spectra[0].acquisition.analyzer, MassAnalyzer::Astral);
    assert_eq!(spectra[0].acquisition.label(), "astral/hcd");
    assert_eq!(spectra[1].acquisition, spectra[0].acquisition);
    assert_eq!(
        spectra[1].acquisition,
        AcquisitionGroup::from_thermo_filter(filter)
    );
    Ok(())
}

#[test]
fn decodes_little_endian_arrays_and_rejects_bad_lengths_and_types() {
    use super::{decode_charge_array, decode_float_array, Dtype};
    let f32s: Vec<u8> = [1.5f32, -2.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    assert_eq!(decode_float_array(&f32s, Dtype::F32).unwrap(), [1.5, -2.0]);
    let f64s: Vec<u8> = [400.25f64].iter().flat_map(|v| v.to_le_bytes()).collect();
    assert_eq!(decode_float_array(&f64s, Dtype::F64).unwrap(), [400.25]);
    assert!(decode_float_array(&[], Dtype::F64).unwrap().is_empty());
    assert!(matches!(
        decode_float_array(&f32s[..7], Dtype::F32),
        Err(MzMLError::Malformed)
    ));
    assert!(matches!(
        decode_float_array(&f64s[..5], Dtype::F64),
        Err(MzMLError::Malformed)
    ));
    assert!(matches!(
        decode_float_array(&f32s, Dtype::I32),
        Err(MzMLError::InvalidFloatArrayType)
    ));
    assert!(matches!(
        decode_float_array(&f64s, Dtype::I64),
        Err(MzMLError::InvalidFloatArrayType)
    ));

    let i64s: Vec<u8> = [0i64, 3, 255]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    assert_eq!(decode_charge_array(&i64s, Dtype::I64).unwrap(), [0, 3, 255]);
    assert!(matches!(
        decode_charge_array(&i64s[..9], Dtype::I64),
        Err(MzMLError::Malformed)
    ));
    let i32s: Vec<u8> = [2i32, 256].iter().flat_map(|v| v.to_le_bytes()).collect();
    assert!(matches!(
        decode_charge_array(&i32s, Dtype::I32),
        Err(MzMLError::InvalidFragmentCharge(256))
    ));
    let negative: Vec<u8> = (-1i32).to_le_bytes().to_vec();
    assert!(matches!(
        decode_charge_array(&negative, Dtype::I32),
        Err(MzMLError::InvalidFragmentCharge(-1))
    ));
    assert!(matches!(
        decode_charge_array(&i32s[..3], Dtype::I32),
        Err(MzMLError::Malformed)
    ));
    assert!(matches!(
        decode_charge_array(&f32s, Dtype::F32),
        Err(MzMLError::InvalidChargeArrayType)
    ));
    assert!(matches!(
        decode_charge_array(&f64s, Dtype::F64),
        Err(MzMLError::InvalidChargeArrayType)
    ));
}

const MZ_400_500_600_ZLIB: &str = "eJxjYACBSgcw5VAPoQ80OQAAGlQDOw==";
const INTENSITY_100X3_F32: &str = "AADIQgAAyEIAAMhC";
const NOISE_2_4_5_F32: &str = "AAAAQAAAgEAAAKBA";

fn simple_spectrum(id: &str, ms_level: u8, tic: &str, scan_params: &str, extra: &str) -> String {
    format!(
        r#"<spectrum id="{id}">
          <cvParam accession="MS:1000511" value="{ms_level}"/>
          <cvParam accession="MS:1000128"/>
          <cvParam accession="MS:1000285" value="{tic}"/>
          <scanList count="1"><scan>{scan_params}</scan></scanList>
          {extra}
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam accession="MS:1000514"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1000574"/>
              <binary>{MZ_400_500_600_ZLIB}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam accession="MS:1000515"/>
              <cvParam accession="MS:1000521"/>
              <cvParam accession="MS:1000576"/>
              <binary>{INTENSITY_100X3_F32}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#
    )
}

fn wrap(spectra: &[String]) -> String {
    format!(
        "<mzML><run><spectrumList count=\"{}\">{}</spectrumList></run></mzML>",
        spectra.len(),
        spectra.join("\n")
    )
}

#[tokio::test]
async fn zlib_arrays_seconds_and_isolation_window() -> Result<(), MzMLError> {
    let precursor = r#"<precursorList count="1"><precursor spectrumRef="scan=1">
          <isolationWindow>
            <cvParam accession="MS:1000827" value="450.5"/>
            <cvParam accession="MS:1000828" value="0.7"/>
            <cvParam accession="MS:1000829" value="0.8"/>
          </isolationWindow>
          <selectedIonList count="1"><selectedIon>
            <cvParam accession="MS:1000744" value="0"/>
            <cvParam accession="MS:1000041" value="3"/>
            <cvParam accession="MS:1000042" value="1234.5"/>
          </selectedIon></selectedIonList>
        </precursor></precursorList>"#;
    let input = wrap(&[simple_spectrum(
        "scan=2",
        2,
        "300",
        r#"<cvParam accession="MS:1000016" value="90" unitAccession="UO:0000010"/>
           <cvParam accession="MS:1000927" value="12.5"/>"#,
        precursor,
    )]);
    let spectra = MzMLReader::with_file_id(4).parse(input.as_bytes()).await?;
    assert_eq!(spectra.len(), 1);
    let s = &spectra[0];
    assert_eq!(s.file_id, 4);
    assert_eq!(s.id, "scan=2");
    assert_eq!(s.representation, Representation::Profile);
    assert_eq!(s.mz, [400.0, 500.0, 600.0]);
    assert_eq!(s.intensity, [100.0, 100.0, 100.0]);
    assert!((s.scan_start_time - 1.5).abs() < 1e-6);
    assert_eq!(s.ion_injection_time, 12.5);
    assert_eq!(s.total_ion_current, 300.0);
    let p = &s.precursors[0];
    // A zero selected-ion m/z falls back to the isolation window target.
    assert_eq!(p.mz, 450.5);
    assert_eq!(p.charge, Some(3));
    assert_eq!(p.intensity, Some(1234.5));
    assert_eq!(p.spectrum_ref.as_deref(), Some("scan=1"));
    assert_eq!(p.isolation_window, Some(Tolerance::Da(-0.7, 0.8)));
    Ok(())
}

#[tokio::test]
async fn scan_start_time_requires_a_known_unit() {
    let input = wrap(&[simple_spectrum(
        "scan=1",
        2,
        "300",
        r#"<cvParam accession="MS:1000016" value="90"/>"#,
        "",
    )]);
    let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
    assert!(matches!(result, Err(MzMLError::Malformed)));
}

#[tokio::test]
async fn ms_level_filter_keeps_only_requested_level() -> Result<(), MzMLError> {
    let minutes = r#"<cvParam accession="MS:1000016" value="2" unitAccession="UO:0000031"/>"#;
    let input = wrap(&[
        simple_spectrum("scan=1", 1, "300", minutes, ""),
        simple_spectrum("scan=2", 2, "300", minutes, ""),
        simple_spectrum("scan=3", 1, "300", minutes, ""),
    ]);
    let ms1 = MzMLReader::with_file_id_and_level_filter(0, 1)
        .parse(input.as_bytes())
        .await?;
    let ids: Vec<&str> = ms1.iter().map(|s| s.id.as_str()).collect();
    assert_eq!(ids, ["scan=1", "scan=3"]);
    assert!(ms1.iter().all(|s| s.mz == [400.0, 500.0, 600.0]));
    let ms2 = MzMLReader::with_file_id_and_level_filter(0, 2)
        .parse(input.as_bytes())
        .await?;
    assert_eq!(ms2.len(), 1);
    assert_eq!(ms2[0].id, "scan=2");
    assert_eq!(ms2[0].scan_start_time, 2.0);
    Ok(())
}

#[tokio::test]
async fn signal_to_noise_divides_intensity_at_requested_level() -> Result<(), MzMLError> {
    let noise = format!(
        r#"<binaryDataArrayList count="1"><binaryDataArray>
             <cvParam accession="MS:1002744"/>
             <cvParam accession="MS:1000521"/>
             <binary>{NOISE_2_4_5_F32}</binary>
           </binaryDataArray></binaryDataArrayList>"#
    );
    let minutes = r#"<cvParam accession="MS:1000016" value="2" unitAccession="UO:0000031"/>"#;
    let input = wrap(&[
        simple_spectrum("scan=1", 1, "300", minutes, &noise),
        simple_spectrum("scan=2", 2, "300", minutes, &noise),
    ]);
    let spectra = MzMLReader::with_file_id(0)
        .set_signal_to_noise(Some(2))
        .parse(input.as_bytes())
        .await?;
    assert_eq!(spectra.len(), 2);
    // MS1 is left untouched; MS2 intensities become S/N ratios.
    assert_eq!(spectra[0].intensity, [100.0, 100.0, 100.0]);
    assert_eq!(spectra[1].intensity, [50.0, 25.0, 20.0]);
    Ok(())
}

#[tokio::test]
async fn structural_errors_are_reported() {
    let missing_accession = wrap(&[r#"<spectrum id="s"><cvParam value="2"/></spectrum>"#.into()]);
    assert!(matches!(
        MzMLReader::with_file_id(0)
            .parse(missing_accession.as_bytes())
            .await,
        Err(MzMLError::Malformed)
    ));

    let missing_id =
        wrap(&[r#"<spectrum><cvParam accession="MS:1000511" value="2"/></spectrum>"#.into()]);
    assert!(matches!(
        MzMLReader::with_file_id(0)
            .parse(missing_id.as_bytes())
            .await,
        Err(MzMLError::Malformed)
    ));

    let bad_level = wrap(&[
        r#"<spectrum id="s"><cvParam accession="MS:1000511" value="two"/></spectrum>"#.into(),
    ]);
    assert!(matches!(
        MzMLReader::with_file_id(0)
            .parse(bad_level.as_bytes())
            .await,
        Err(MzMLError::IntError(_))
    ));

    let unknown_group =
        wrap(&[r#"<spectrum id="s"><referenceableParamGroupRef ref="nope"/></spectrum>"#.into()]);
    assert!(matches!(
        MzMLReader::with_file_id(0).parse(unknown_group.as_bytes()).await,
        Err(MzMLError::UnknownReferenceableParamGroup(id)) if id == "nope"
    ));

    let entity = wrap(&[r#"<spectrum id="s"><binaryDataArrayList><binaryDataArray>
        <cvParam accession="MS:1000514"/><binary>&amp;AAAA</binary>
        </binaryDataArray></binaryDataArrayList></spectrum>"#
        .into()]);
    assert!(matches!(
        MzMLReader::with_file_id(0).parse(entity.as_bytes()).await,
        Err(MzMLError::BinaryEntityReference)
    ));
}

#[tokio::test]
async fn zero_tic_spectra_are_dropped_without_a_placeholder() -> Result<(), MzMLError> {
    let minutes = r#"<cvParam accession="MS:1000016" value="2" unitAccession="UO:0000031"/>"#;
    let input = wrap(&[
        simple_spectrum("scan=1", 2, "0", minutes, ""),
        simple_spectrum("scan=2", 2, "300", minutes, ""),
    ]);
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    let ids: Vec<&str> = spectra.iter().map(|s| s.id.as_str()).collect();
    assert_eq!(ids, ["scan=2"]);
    assert_eq!(spectra[0].mz, [400.0, 500.0, 600.0]);
    Ok(())
}

/// A spectrum whose single m/z array carries `params` and `blob`, so a test
/// can declare an encoding the reader does not support or hand it a payload
/// that does not decode.
fn spectrum_with_mz_array(id: &str, params: &str, blob: &str) -> String {
    format!(
        r#"<spectrum id="{id}">
          <cvParam accession="MS:1000511" value="2"/>
          <cvParam accession="MS:1000128"/>
          <cvParam accession="MS:1000285" value="300"/>
          <scanList count="1"><scan>
            <cvParam accession="MS:1000016" value="90" unitAccession="UO:0000010"/>
          </scan></scanList>
          <binaryDataArrayList count="1">
            <binaryDataArray>
              <cvParam accession="MS:1000514"/>
              <cvParam accession="MS:1000523"/>
              {params}
              <binary>{blob}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#
    )
}

fn base64_of(bytes: &[u8]) -> String {
    use base64::Engine;
    base64::engine::general_purpose::STANDARD.encode(bytes)
}

fn zlib_bytes_of(blob: &str) -> Vec<u8> {
    use base64::Engine;
    base64::engine::general_purpose::STANDARD
        .decode(blob)
        .expect("fixture is valid base64")
}

#[tokio::test]
async fn numpress_arrays_are_rejected_by_accession() {
    // Numpress bytes are not IEEE floats; before this they were read as
    // floats, which gave wrong m/z values with no error at all.
    for (accession, name) in [
        ("MS:1002312", "linear prediction"),
        ("MS:1002313", "positive integer"),
        ("MS:1002314", "short logged float"),
        ("MS:1002746", "linear prediction followed by zlib"),
        ("MS:1002747", "positive integer followed by zlib"),
        ("MS:1002748", "short logged float followed by zlib"),
    ] {
        let input = wrap(&[spectrum_with_mz_array(
            "scan=1",
            &format!(r#"<cvParam accession="{accession}"/>"#),
            MZ_400_500_600_ZLIB,
        )]);
        let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
        match result {
            Err(MzMLError::UnsupportedCV(message)) => {
                assert!(
                    message.contains(accession),
                    "{accession} ({name}) missing from {message:?}"
                );
            }
            other => panic!("{accession} ({name}) was accepted: {other:?}"),
        }
    }
}

#[tokio::test]
async fn spectra_keep_file_order_across_decode_batches() -> Result<(), MzMLError> {
    let input = wrap(
        &(1..=6)
            .map(|n| {
                simple_spectrum(
                    &format!("scan={n}"),
                    2,
                    "300",
                    r#"<cvParam accession="MS:1000016" value="90" unitAccession="UO:0000010"/>"#,
                    "",
                )
            })
            .collect::<Vec<_>>(),
    );
    // One byte of base64 per batch: every spectrum takes the mid-parse flush,
    // so this covers batch boundaries and the `pending_bytes` reset.
    let mut reader = MzMLReader::with_file_id(0);
    reader.set_decode_batch_bytes(1);
    let spectra = reader.parse(input.as_bytes()).await?;
    assert_eq!(
        spectra.iter().map(|s| s.id.as_str()).collect::<Vec<_>>(),
        ["scan=1", "scan=2", "scan=3", "scan=4", "scan=5", "scan=6"]
    );
    for spectrum in &spectra {
        assert_eq!(spectrum.mz, [400.0, 500.0, 600.0]);
        assert_eq!(spectrum.intensity, [100.0, 100.0, 100.0]);
    }
    Ok(())
}

#[tokio::test]
async fn a_truncated_zlib_array_is_invalid_data() {
    let complete = zlib_bytes_of(MZ_400_500_600_ZLIB);
    let input = wrap(&[spectrum_with_mz_array(
        "scan=1",
        r#"<cvParam accession="MS:1000574"/>"#,
        &base64_of(&complete[..complete.len() - 4]),
    )]);
    let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
    assert!(
        matches!(&result, Err(MzMLError::IOError(error))
            if error.kind() == std::io::ErrorKind::InvalidData),
        "truncated zlib gave {result:?}"
    );
}

#[tokio::test]
async fn a_payload_that_is_not_zlib_is_invalid_data() {
    let input = wrap(&[spectrum_with_mz_array(
        "scan=1",
        r#"<cvParam accession="MS:1000574"/>"#,
        &base64_of(b"these bytes are not a zlib stream"),
    )]);
    let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
    assert!(
        matches!(&result, Err(MzMLError::IOError(error))
            if error.kind() == std::io::ErrorKind::InvalidData),
        "non-zlib payload gave {result:?}"
    );
}

#[tokio::test]
async fn the_first_corrupt_array_in_file_order_is_reported() {
    // Two bad arrays in one batch, failing in different ways: the reported
    // error must be the earlier spectrum's, not whichever worker finished
    // first.
    let input = wrap(&[
        spectrum_with_mz_array(
            "scan=1",
            r#"<cvParam accession="MS:1000576"/>"#,
            "@@@@not base64",
        ),
        spectrum_with_mz_array(
            "scan=2",
            r#"<cvParam accession="MS:1000574"/>"#,
            &base64_of(b"these bytes are not a zlib stream"),
        ),
    ]);
    let result = MzMLReader::with_file_id(0).parse(input.as_bytes()).await;
    assert!(
        matches!(&result, Err(MzMLError::Base64Error(_))),
        "expected the first spectrum's base64 error, got {result:?}"
    );
}

#[tokio::test]
async fn ms1_arrays_are_not_decoded_when_the_search_reads_only_ms2() -> Result<(), MzMLError> {
    let minutes = |rt: &str| {
        format!(
            r#"<cvParam accession="MS:1000016" value="{rt}" unitAccession="UO:0000031"/>
               <cvParam accession="MS:1000927" value="25"/>"#
        )
    };
    let input = wrap(&[
        simple_spectrum("scan=1", 1, "300", &minutes("1"), ""),
        simple_spectrum("scan=2", 2, "200", &minutes("2"), ""),
        simple_spectrum("scan=3", 1, "400", &minutes("3"), ""),
        simple_spectrum("scan=4", 2, "250", &minutes("4"), ""),
    ]);
    let full = MzMLReader::with_file_id(5).parse(input.as_bytes()).await?;
    // A batch per spectrum, so the skip is also crossed with the mid-parse flush.
    let mut reader = MzMLReader::with_file_id(5);
    reader.set_decode_ms1(false).set_decode_batch_bytes(1);
    let skipped = reader.parse(input.as_bytes()).await?;

    // Every spectrum is still there, in file order, with its metadata.
    assert_eq!(skipped.len(), full.len());
    for (skipped, full) in skipped.iter().zip(&full) {
        assert_eq!(skipped.id, full.id);
        assert_eq!(skipped.file_id, full.file_id);
        assert_eq!(skipped.ms_level, full.ms_level);
        assert_eq!(skipped.scan_start_time, full.scan_start_time);
        assert_eq!(skipped.ion_injection_time, full.ion_injection_time);
        assert_eq!(skipped.total_ion_current, full.total_ion_current);
        assert_eq!(skipped.representation, full.representation);
        if full.ms_level == 1 {
            // MS1: kept without peaks, and marked so nothing counts it as read.
            assert!(skipped.metadata_only, "{}", skipped.id);
            assert!(skipped.mz.is_empty() && skipped.intensity.is_empty());
        } else {
            // MS2: decoded exactly as before.
            assert!(!skipped.metadata_only);
            assert_eq!(skipped.mz, full.mz);
            assert_eq!(skipped.intensity, full.intensity);
            assert_eq!(
                format!("{:?}", skipped.precursors),
                format!("{:?}", full.precursors)
            );
        }
    }
    // The default reads MS1 peaks, as it always has.
    assert!(full.iter().all(|s| !s.metadata_only && s.mz.len() == 3));
    Ok(())
}

/// An mzML spectrum at `level` with two peaks and, when `mobility` is given,
/// an `MS:1003006` array with `unit`.
fn spectrum_with_mobility(level: u8, mobility: Option<(&[f64], &str)>) -> String {
    let array = |accession: &str, values: &[f64], unit: &str| {
        let bytes: Vec<u8> = values
            .iter()
            .flat_map(|value| value.to_le_bytes())
            .collect();
        let unit = if unit.is_empty() {
            String::new()
        } else {
            format!(r#" unitAccession="{unit}""#)
        };
        format!(
            r#"<binaryDataArray><cvParam accession="{accession}"{unit}/>
            <cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/>
            <binary>{}</binary></binaryDataArray>"#,
            base64_of(&bytes)
        )
    };
    format!(
        r#"<mzML><run><spectrumList count="1"><spectrum id="test">
        <cvParam accession="MS:1000511" value="{level}"/><cvParam accession="MS:1000285" value="33"/>
        {}{}{}</spectrum></spectrumList></run></mzML>"#,
        array("MS:1000514", &[601.0, 501.0], "MS:1000040"),
        array("MS:1000515", &[11.0, 22.0], "MS:1000131"),
        mobility
            .map(|(values, unit)| array("MS:1003006", values, unit))
            .unwrap_or_default(),
    )
}

/// Ported from upstream Sage 3b403bb (lazear/sage#247): MS1 inverse ion
/// mobility arrays are read; MS2 ones are ignored; a wrong length or unit is
/// an error.
#[tokio::test]
async fn reads_ms1_inverse_ion_mobility_arrays() -> Result<(), MzMLError> {
    for level in [1, 2] {
        let xml = spectrum_with_mobility(level, Some((&[1.2, 0.9], "MS:1002814")));
        let spectra = MzMLReader::with_file_id(0).parse(xml.as_bytes()).await?;
        assert_eq!(spectra.len(), 1);
        assert_eq!(spectra[0].mz, vec![601.0, 501.0]);
        assert_eq!(spectra[0].intensity, vec![11.0, 22.0]);
        assert_eq!(spectra[0].mobility, (level == 1).then(|| vec![1.2, 0.9]));
    }
    for (mobility, unit) in [
        (&[1.2][..], "MS:1002814"),
        (&[1.2, 0.9][..], "UO:0000028"),
        (&[1.2, 0.9][..], ""),
    ] {
        let xml = spectrum_with_mobility(1, Some((mobility, unit)));
        assert!(
            MzMLReader::with_file_id(0)
                .parse(xml.as_bytes())
                .await
                .is_err(),
            "{} values, unit {unit:?}",
            mobility.len()
        );
    }
    Ok(())
}

#[tokio::test]
async fn an_ms1_spectrum_without_a_mobility_array_has_none() -> Result<(), MzMLError> {
    let xml = spectrum_with_mobility(1, None);
    let spectra = MzMLReader::with_file_id(0).parse(xml.as_bytes()).await?;
    assert_eq!(spectra[0].mz, vec![601.0, 501.0]);
    assert_eq!(spectra[0].mobility, None);
    Ok(())
}

#[tokio::test]
async fn ms1_mobility_is_not_read_when_ms1_arrays_are_skipped() -> Result<(), MzMLError> {
    let xml = spectrum_with_mobility(1, Some((&[1.2, 0.9], "MS:1002814")));
    let mut reader = MzMLReader::with_file_id(0);
    reader.set_decode_ms1(false);
    let spectra = reader.parse(xml.as_bytes()).await?;
    assert_eq!(spectra[0].mobility, None);
    assert!(spectra[0].mz.is_empty());
    Ok(())
}

/// An MS2 spectrum as msconvert writes a timsTOF PASEF spectrum: the
/// precursor's mobility range as spectrum-level userParams, and MS:1002815 on
/// the selected ion only when `selected_ion_mobility` is given.
fn msconvert_tims_ms2(unit: &str, selected_ion_mobility: Option<f32>) -> String {
    msconvert_tims_ms2_with(unit, selected_ion_mobility, (1.20, 1.24), 1)
}

/// As [`msconvert_tims_ms2`], with the limits `(lower, upper)` and
/// `precursors` precursors.
fn msconvert_tims_ms2_with(
    unit: &str,
    selected_ion_mobility: Option<f32>,
    (lower, upper): (f32, f32),
    precursors: usize,
) -> String {
    let selected = selected_ion_mobility
        .map(|value| format!(r#"<cvParam accession="MS:1002815" value="{value}"/>"#))
        .unwrap_or_default();
    let precursor = format!(
        r#"<precursor><selectedIonList count="1"><selectedIon>
        <cvParam accession="MS:1000744" value="500.5"/><cvParam accession="MS:1000041" value="2"/>{selected}
        </selectedIon></selectedIonList></precursor>"#
    );
    format!(
        r#"<mzML><run><spectrumList count="1"><spectrum id="merged=1 frame=2">
        <cvParam accession="MS:1000511" value="2"/><cvParam accession="MS:1000285" value="33"/>
        <userParam name="ion mobility lower limit" value="{lower}" type="xsd:double" unitAccession="{unit}"/>
        <userParam name="ion mobility upper limit" value="{upper}" type="xsd:double" unitAccession="{unit}"/>
        <precursorList count="{precursors}">{}</precursorList>
        </spectrum></spectrumList></run></mzML>"#,
        precursor.repeat(precursors)
    )
}

/// A frame-wide range (a spectrum summed over a whole frame, as without
/// --ddaProcessing) or several precursors sharing one range give no
/// precursor mobility: the midpoint would be wrong for most of them.
#[tokio::test]
async fn precursor_mobility_is_not_guessed_from_a_wide_or_shared_range() -> Result<(), MzMLError> {
    let parse =
        |xml: String| async move { MzMLReader::with_file_id(0).parse(xml.as_bytes()).await };
    let wide = parse(msconvert_tims_ms2_with(
        "MS:1002814",
        None,
        (0.641, 1.482),
        1,
    ))
    .await?;
    assert_eq!(wide[0].precursors[0].inverse_ion_mobility, None);
    let wide_shared = parse(msconvert_tims_ms2_with(
        "MS:1002814",
        None,
        (0.641, 1.482),
        3,
    ))
    .await?;
    assert_eq!(wide_shared[0].precursors.len(), 3);
    assert!(wide_shared[0]
        .precursors
        .iter()
        .all(|p| p.inverse_ion_mobility.is_none()));
    let narrow_shared = parse(msconvert_tims_ms2_with("MS:1002814", None, (1.20, 1.24), 2)).await?;
    assert!(narrow_shared[0]
        .precursors
        .iter()
        .all(|p| p.inverse_ion_mobility.is_none()));
    // The cap admits a PASEF isolation with room to spare.
    let narrow = parse(msconvert_tims_ms2_with("MS:1002814", None, (1.20, 1.29), 1)).await?;
    assert!(narrow[0].precursors[0].inverse_ion_mobility.is_some());
    Ok(())
}

#[tokio::test]
async fn precursor_mobility_falls_back_to_the_msconvert_mobility_limits() -> Result<(), MzMLError> {
    let parse =
        |xml: String| async move { MzMLReader::with_file_id(0).parse(xml.as_bytes()).await };
    let spectra = parse(msconvert_tims_ms2("MS:1002814", None)).await?;
    let mobility = spectra[0].precursors[0].inverse_ion_mobility.unwrap();
    assert!((mobility - 1.22).abs() < 1e-6, "{mobility}");
    // MS:1002815, when written, wins.
    let spectra = parse(msconvert_tims_ms2("MS:1002814", Some(1.205))).await?;
    assert_eq!(spectra[0].precursors[0].inverse_ion_mobility, Some(1.205));
    // Limits in another unit are not read as 1/K0.
    let spectra = parse(msconvert_tims_ms2("UO:0000028", None)).await?;
    assert_eq!(spectra[0].precursors[0].inverse_ion_mobility, None);
    Ok(())
}

#[tokio::test]
async fn reads_the_ms1_scan_mode_and_window() -> Result<(), MzMLError> {
    use sage_core::spectrum::Ms1Scan;
    let input = r#"
    <mzML><run><spectrumList count="6">
      <spectrum id="full">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
          <cvParam accession="MS:1000512" value="FTMS + p NSI Full ms [350.00-1650.00]"/>
          <scanWindowList count="1"><scanWindow>
            <cvParam accession="MS:1000501" value="350"/>
            <cvParam accession="MS:1000500" value="1650"/>
          </scanWindow></scanWindowList>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="sim term">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <cvParam accession="MS:1000582"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
          <scanWindowList count="1"><scanWindow>
            <cvParam accession="MS:1000501" value="500"/>
            <cvParam accession="MS:1000500" value="510"/>
          </scanWindow></scanWindowList>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="zoom term">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <cvParam accession="MS:1000497"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="sim filter">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
          <cvParam accession="MS:1000512" value="FTMS + p NSI SIM ms [600.00-610.00]"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="zoom filter">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
          <cvParam accession="MS:1000512" value="ITMS + p NSI d Z ms [447.00-457.00]"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum id="bare">
        <cvParam accession="MS:1000511" value="1"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <scanList count="1"><scan>
          <cvParam accession="MS:1000016" value="1.0" unitAccession="UO:0000031"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEEAAPBB</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    let read = spectra
        .iter()
        .map(|spectrum| {
            (
                spectrum.id.as_str(),
                spectrum.ms1_scan,
                spectrum.scan_window,
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        read,
        [
            ("full", Ms1Scan::Full, Some((350.0, 1650.0))),
            // The spectrum-type terms, MS:1000582 and MS:1000497.
            (
                "sim term",
                Ms1Scan::SelectedIonMonitoring,
                Some((500.0, 510.0))
            ),
            ("zoom term", Ms1Scan::Zoom, None),
            // A Thermo filter names the mode and, without a scanWindow, the window.
            (
                "sim filter",
                Ms1Scan::SelectedIonMonitoring,
                Some((600.0, 610.0))
            ),
            ("zoom filter", Ms1Scan::Zoom, Some((447.0, 457.0))),
            ("bare", Ms1Scan::Full, None),
        ]
    );
    Ok(())
}

/// One MS2 spectrum with the given precursor XML, and an mz/intensity pair.
fn ms2_with_precursor(precursor: &str, level: u8) -> String {
    format!(
        r#"<mzML><run><spectrumList count="1">
      <spectrum id="scan=5">
        <cvParam accession="MS:1000511" value="{level}"/>
        <cvParam accession="MS:1000285" value="60"/>
        <precursorList count="1">{precursor}</precursorList>
      </spectrum>
    </spectrumList></run></mzML>"#
    )
}

#[tokio::test]
async fn the_isolation_window_is_relative_to_the_selected_mz() -> Result<(), MzMLError> {
    // Target 500.0 +- 0.5; the selected ion is 500.2. The acquired window
    // is 499.5-500.5, so around 500.2 it reaches 0.7 below and 0.3 above.
    let input = ms2_with_precursor(
        r#"<precursor spectrumRef="scan=4">
            <isolationWindow>
              <cvParam accession="MS:1000827" value="500.0"/>
              <cvParam accession="MS:1000828" value="0.5"/>
              <cvParam accession="MS:1000829" value="0.5"/>
            </isolationWindow>
            <selectedIonList count="1"><selectedIon>
              <cvParam accession="MS:1000744" value="500.2"/>
            </selectedIon></selectedIonList>
          </precursor>"#,
        2,
    );
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    let precursor = &spectra[0].precursors[0];
    assert_eq!(precursor.mz, 500.2);
    let Some(Tolerance::Da(lo, hi)) = precursor.isolation_window else {
        panic!("{:?}", precursor.isolation_window)
    };
    assert!(
        (lo + 0.7).abs() < 1e-4 && (hi - 0.3).abs() < 1e-4,
        "{lo} {hi}"
    );
    Ok(())
}

#[tokio::test]
async fn an_annotated_charge_of_zero_is_an_unknown_charge() -> Result<(), MzMLError> {
    let input = ms2_with_precursor(
        r#"<precursor><selectedIonList count="1"><selectedIon>
              <cvParam accession="MS:1000744" value="600.0"/>
              <cvParam accession="MS:1000041" value="0"/>
            </selectedIon></selectedIonList></precursor>"#,
        2,
    );
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    assert_eq!(spectra[0].precursors[0].charge, None);
    Ok(())
}

#[tokio::test]
async fn an_ms3_precursor_keeps_its_ms2_link_without_an_mz() -> Result<(), MzMLError> {
    // SPS-MS3: the reporter scan names its MS2 scan but no m/z.
    let ms3 = r#"<precursor spectrumRef="scan=4"><activation>
              <cvParam accession="MS:1000422"/>
            </activation></precursor>"#;
    let input = ms2_with_precursor(ms3, 3);
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    assert_eq!(spectra[0].precursors.len(), 1);
    assert_eq!(
        spectra[0].precursors[0].spectrum_ref.as_deref(),
        Some("scan=4")
    );
    // An MS2 precursor without an m/z is still dropped.
    let input = ms2_with_precursor(ms3, 2);
    let spectra = MzMLReader::with_file_id(0).parse(input.as_bytes()).await?;
    assert!(spectra[0].precursors.is_empty());
    Ok(())
}

#[tokio::test]
async fn mz_and_intensity_arrays_of_different_lengths_are_an_error() {
    // Three m/z values, two intensities.
    let input = r#"
    <mzML><run><spectrumList count="1">
      <spectrum id="scan=short">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUAAAAAAAEB/QAAAAAAAwIJA</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQAAoEE=</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>
    "#;
    assert!(MzMLReader::with_file_id(0)
        .parse(input.as_bytes())
        .await
        .is_err());
}

#[tokio::test]
async fn a_truncated_or_malformed_file_is_an_error() {
    let complete = ms2_with_precursor(
        r#"<precursor><selectedIonList count="1"><selectedIon>
              <cvParam accession="MS:1000744" value="600.0"/>
            </selectedIon></selectedIonList></precursor>"#,
        2,
    );
    assert!(MzMLReader::with_file_id(0)
        .parse(complete.as_bytes())
        .await
        .is_ok());
    // Cut after the spectrum, before the list closes: a transfer that
    // stopped short.
    let cut = &complete[..complete.find("</spectrumList>").unwrap()];
    assert!(MzMLReader::with_file_id(0)
        .parse(cut.as_bytes())
        .await
        .is_err());
    // A broken tag inside the file.
    let broken = complete.replace("</precursorList>", "</precursorList</spectrum>");
    assert!(MzMLReader::with_file_id(0)
        .parse(broken.as_bytes())
        .await
        .is_err());
}

#[tokio::test]
async fn arrays_shorter_than_the_declared_length_are_an_error() {
    // defaultArrayLength 3; one m/z and one intensity decoded.
    let spectrum = |declared: usize| {
        format!(
            r#"<mzML><run><spectrumList count="1">
      <spectrum id="scan=short" defaultArrayLength="{declared}">
        <cvParam accession="MS:1000511" value="2"/>
        <cvParam accession="MS:1000127"/>
        <cvParam accession="MS:1000285" value="60"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam accession="MS:1000514"/>
            <cvParam accession="MS:1000523"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAAAAAAeUA=</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam accession="MS:1000515"/>
            <cvParam accession="MS:1000521"/>
            <cvParam accession="MS:1000576"/>
            <binary>AAAgQQ==</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList></run></mzML>"#
        )
    };
    let reader = MzMLReader::with_file_id(0);
    assert!(reader.parse(spectrum(1).as_bytes()).await.is_ok());
    // Arrays that state their own length override the spectrum's.
    let own = spectrum(3).replace("<binaryDataArray>", r#"<binaryDataArray arrayLength="1">"#);
    assert!(reader.parse(own.as_bytes()).await.is_ok());
    let result = reader.parse(spectrum(3).as_bytes()).await;
    assert!(
        matches!(result, Err(MzMLError::ArrayLengths(ref id)) if id == "scan=short"),
        "{result:?}"
    );
}

/// A diode array spectrum as msconvert writes it: a spectrum type, no MS level,
/// and wavelengths where a mass spectrum has m/z.
fn ultraviolet_spectrum(id: &str, accession: &str, params: &str) -> String {
    format!(
        r#"<spectrum id="{id}" defaultArrayLength="3">
          <cvParam accession="{accession}"/>
          <cvParam accession="MS:1000128"/>
          {params}
          <scanList count="1"><scan>
            <cvParam accession="MS:1000016" value="1" unitAccession="UO:0000031"/>
          </scan></scanList>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam accession="MS:1000617"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1000574"/>
              <binary>{MZ_400_500_600_ZLIB}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam accession="MS:1000515"/>
              <cvParam accession="MS:1000521"/>
              <cvParam accession="MS:1000576"/>
              <binary>{INTENSITY_100X3_F32}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#
    )
}

#[tokio::test]
async fn spectra_of_light_are_left_out() -> Result<(), MzMLError> {
    let time = r#"<cvParam accession="MS:1000016" value="1" unitAccession="UO:0000031"/>"#;
    let zero_tic = r#"<cvParam accession="MS:1000285" value="0"/>"#;
    let level = r#"<cvParam accession="MS:1000511" value="1"/>"#;
    // Each stands before a mass spectrum, which it must not take with it.
    let xml = wrap(&[
        ultraviolet_spectrum("uv=1", "MS:1000804", ""),
        simple_spectrum("scan=1", 1, "300", time, ""),
        ultraviolet_spectrum("uv=2", "MS:1000805", zero_tic),
        simple_spectrum("scan=2", 2, "300", time, ""),
        ultraviolet_spectrum("uv=3", "MS:1000806", level),
        simple_spectrum("scan=3", 1, "300", time, ""),
    ]);
    for decode_ms1 in [true, false] {
        let mut reader = MzMLReader::with_file_id(0);
        reader.set_decode_ms1(decode_ms1);
        let spectra = reader.parse(xml.as_bytes()).await?;
        let read: Vec<_> = spectra.iter().map(|s| (&s.id[..], s.ms_level)).collect();
        assert_eq!(read, [("scan=1", 1), ("scan=2", 2), ("scan=3", 1)]);
        assert_eq!(spectra[1].mz, [400.0, 500.0, 600.0]);
    }
    Ok(())
}

/// Only the spectrum type exempts a spectrum: a mass spectrum without its m/z
/// array is damaged, also when it follows one of light.
#[tokio::test]
async fn a_mass_spectrum_with_unequal_arrays_still_fails_beside_one_of_light() {
    for (kind, level) in [("MS:1000579", 1), ("MS:1000580", 2)] {
        let level = format!(r#"<cvParam accession="MS:1000511" value="{level}"/>"#);
        let xml = wrap(&[
            ultraviolet_spectrum("uv=1", "MS:1000804", ""),
            ultraviolet_spectrum("scan=1", kind, &level),
        ]);
        let error = MzMLReader::with_file_id(0)
            .parse(xml.as_bytes())
            .await
            .unwrap_err();
        assert!(matches!(&error, MzMLError::ArrayLengths(id) if id == "scan=1"));
        assert_eq!(
            error.to_string(),
            "spectrum scan=1: its m/z and intensity arrays differ in length"
        );
    }
}
