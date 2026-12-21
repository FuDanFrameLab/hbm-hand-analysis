function exportVecGraphPDF(f, viewPoint, filePath, fileName, exportType)
% Export a figure at the specified view angle. The default raster resolution is 600 dpi.

    if nargin < 5
        exportType = 'bitmap';
    end

    if ~ismember(lower(exportType), {'vector', 'bitmap'})
        error('exportType must be ''vector'' or ''bitmap''');
    end

    figure(f);
    view(viewPoint);

    output_dir = filePath;
    filename = fullfile(output_dir, fileName);

    switch lower(exportType)
        case 'vector'
            set(f, 'Renderer', 'opengl');
            exportgraphics(f, filename, 'ContentType', 'vector', 'Append', false);
            fprintf('Exported vector PDF: %s\n', filename);

        case 'bitmap'
            set(f, 'Renderer', 'opengl');
            exportgraphics(f, filename, 'Resolution', 600, 'Append', false);
            fprintf('Exported 600 dpi PDF: %s\n', filename);
    end
end
